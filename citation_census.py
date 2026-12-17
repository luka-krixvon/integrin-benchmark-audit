#!/usr/bin/env python3
"""Census of how the Kapp et al. (2017) integrin selectivity matrix has been reused.

The manuscript claims that this matrix has not yet been adopted as a benchmark for
computational subtype-selectivity prediction.  That is a claim about the absence of a
literature, which is harder to support than a claim about its presence, so it is made
reproducible here rather than asserted.

Method.  Retrieve every work citing DOI 10.1038/srep39805 from two independent citation
graphs (OpenAlex and Semantic Scholar), then filter titles and abstracts locally against
a fixed keyword list covering machine learning, statistical evaluation and computational
prediction.  Every hit is printed in full so a reader can re-judge each one; the script
makes no attempt to classify them automatically beyond the keyword gate.

The point is not that the keyword filter is perfect -- it is not -- but that it is
public, over-inclusive, and applied to the full citing set rather than to a sample.

Network note: requests are sent with a generic User-Agent and no contact address, so
neither citation API's "polite pool" is used.  Both serve anonymous traffic at a lower
rate limit, which is sufficient at this scale.

Usage
-----
    python3 citation_census.py              # query both APIs live, write cache
    python3 citation_census.py --offline    # re-run the filter against the cache
"""

import json
import os
import sys
import unicodedata
import re
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "citation_census_cache.json")

TARGET_DOI = "10.1038/srep39805"
OPENALEX_ID = "W2578530566"
UA = "integrin-benchmark-audit/1.0"

# Over-inclusive on purpose: a false positive costs one line of reading, a false
# negative would hide exactly the paper that falsifies the manuscript's claim.
KEYWORDS = [
    "machine learning", "deep learning", "neural network", "neural net",
    "benchmark", "c-index", "concordance index", "auroc", "roc-auc", "auc-roc",
    "predictive model", "prediction model", "qsar", "qspr",
    "chemoinformatic", "cheminformatic", "transformer", "language model",
    "random forest", "gradient boosting", "xgboost", "support vector",
    "training set", "test set", "cross-validation", "cross validation",
    "held-out", "train/test", "scaffold split", "data split",
    "graph neural", "embedding", "latent representation",
    "in silico prediction", "selectivity prediction", "predicting selectivity",
    "predict selectivity", "subtype selectivity prediction",
    "drug-target interaction", "drug target interaction", "drug–target interaction",
    "deeppurpose", "psichic", "artificial intelligence",
]


def _get(url, attempts=5):
    """GET with exponential backoff.  Both APIs rate-limit anonymous traffic (HTTP
    429), which is the expected failure here, not an error -- retry rather than abort."""
    delay = 2.0
    for attempt in range(1, attempts + 1):
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        try:
            with urllib.request.urlopen(req, timeout=60) as fh:
                return json.load(fh)
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 503) or attempt == attempts:
                raise
            print("      HTTP %d, retrying in %.0fs (attempt %d/%d)"
                  % (exc.code, delay, attempt, attempts))
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def fetch_openalex():
    """Page through the citing works.  Returns [(year, doi, title, abstract)]."""
    out = []
    for page in range(1, 11):
        url = (
            "https://api.openalex.org/works?filter=cites:%s&per-page=200&page=%d"
            "&select=id,display_name,publication_year,doi,abstract_inverted_index"
            % (OPENALEX_ID, page)
        )
        data = _get(url)
        rows = data.get("results", [])
        if not rows:
            break
        for w in rows:
            out.append(
                (
                    w.get("publication_year"),
                    (w.get("doi") or "").replace("https://doi.org/", ""),
                    w.get("display_name") or "",
                    _inverted_to_text(w.get("abstract_inverted_index")),
                )
            )
        time.sleep(1.0)
    return out


def _inverted_to_text(ii):
    if not ii:
        return ""
    pos = {}
    for token, idxs in ii.items():
        for i in idxs:
            pos[i] = token
    return " ".join(pos[i] for i in sorted(pos))


def fetch_s2():
    url = (
        "https://api.semanticscholar.org/graph/v1/paper/DOI:%s/citations"
        "?fields=title,year,externalIds,abstract&limit=1000"
        % urllib.parse.quote(TARGET_DOI)
    )
    data = _get(url)
    out = []
    for rec in data.get("data", []):
        p = rec.get("citingPaper") or {}
        ext = p.get("externalIds") or {}
        out.append(
            (
                p.get("year"),
                ext.get("DOI") or ext.get("ArXiv") or "",
                p.get("title") or "",
                p.get("abstract") or "",
            )
        )
    return out


def screen(rows):
    """Return [(year, doi, title, matched_keywords)] for rows hitting any keyword."""
    hits = []
    for year, doi, title, abstract in rows:
        hay = (title + " " + abstract).lower()
        matched = sorted({k for k in KEYWORDS if k in hay})
        if matched:
            hits.append((year, doi, title, matched))
    return sorted(hits, key=lambda r: -(r[0] or 0))


def norm_title(t):
    """Normalised title, for the second merge pass.  NFKC, strip markup and
    punctuation, collapse whitespace -- enough to join a preprint to its journal
    version when the two graphs give them different DOIs."""
    t = unicodedata.normalize("NFKC", t or "").lower()
    t = re.sub(r"<[^>]+>", " ", t)
    t = re.sub(r"[^a-z0-9]+", " ", t)
    return " ".join(t.split())


def dedupe(rows):
    seen, out = set(), []
    for r in rows:
        key = (r[1] or "").lower() or r[2].lower()
        if key in seen:
            continue
        seen.add(key)
        out.append(r)
    return out


def main():
    offline = "--offline" in sys.argv

    if offline:
        if not os.path.exists(CACHE):
            sys.exit("No cache at %s; run without --offline first." % CACHE)
        blob = json.load(open(CACHE))
        sources = {k: [tuple(r) for r in v] for k, v in blob["sources"].items()}
        print("Offline re-run against cache retrieved %s" % blob["retrieved_utc"])
    else:
        sources = {}
        for name, fn in (("openalex", fetch_openalex), ("semantic_scholar", fetch_s2)):
            try:
                sources[name] = fn()
                print("  %-17s %4d citing records" % (name, len(sources[name])))
            except Exception as exc:  # noqa: BLE001 -- report, never silently skip
                print("  %-17s FAILED: %s" % (name, exc))
                sources[name] = []
        # 2026-12-09: refuse to overwrite the published cache with a failed run.
        # Both fetches are caught above and set to [], so a network outage used to
        # fall straight through to this dump and replace the retrieval the paper
        # cites with two empty lists -- and the percentage below then divided by
        # zero. The cache is released data, not scratch: a run that retrieved
        # nothing has nothing to record.
        if not any(sources.values()):
            sys.exit(
                "Both sources returned no records; refusing to overwrite %s.\n"
                "Check network access, or re-run with --offline to use the "
                "cached retrieval." % CACHE)
        json.dump(
            {
                "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "target_doi": TARGET_DOI,
                "sources": sources,
            },
            open(CACHE, "w"),
        )

    print()
    print("=" * 78)
    print("Citation census for %s" % TARGET_DOI)
    print("=" * 78)

    for name, rows in sorted(sources.items()):
        rows = dedupe(rows)
        hits = screen(rows)
        with_abstract = sum(1 for r in rows if r[3])
        print()
        print("--- %s: %d unique citing works (%d with abstract indexed, %.0f%%)"
              % (name, len(rows), with_abstract,
                 100.0 * with_abstract / len(rows) if rows else 0.0))
        print("    %d matched the computational keyword list:" % len(hits))
        for year, doi, title, matched in hits:
            print("      %s | %s" % (year, doi))
            print("          %s" % title[:96])
            print("          kw: %s" % ", ".join(matched[:7]))

    # The per-source loop above dedupes within each graph and never pools them, so it
    # cannot print the figure the paper quotes.  Pool here, on the same DOI-or-title key,
    # and then merge again on the normalised title: the two graphs between them list
    # preprints and their journal versions under different DOIs, which the DOI key cannot
    # catch.  The paper quotes both numbers, so the script must print both.
    pooled = dedupe([r for rows in sources.values() for r in rows])
    merged, seen_titles, dupes = [], set(), []
    for r in pooled:
        t = norm_title(r[2])
        if t and t in seen_titles:
            dupes.append(r)
            continue
        if t:
            seen_titles.add(t)
        merged.append(r)
    pooled_hits = screen(pooled)
    no_abstract = [r for r in pooled if not r[3]]
    print()
    print("--- pooled across sources")
    print("    %d records after deduplication on DOI" % len(pooled))
    print("    %d distinct works after merging on normalised title (%d duplicates: "
          "preprint/journal pairs, translated versions, chapter editions)"
          % (len(merged), len(dupes)))
    print("    %d of the %d records carry no indexed abstract (%.1f%%) and were screened"
          % (len(no_abstract), len(pooled), 100.0 * len(no_abstract) / len(pooled) if pooled else 0.0))
    print("        on title alone; %d of those matched the keyword list"
          % len(screen(no_abstract)))
    print("    %d computational hits from %d keywords" % (len(pooled_hits), len(KEYWORDS)))

    print()
    print("Each hit above must be read individually.  As of the cached retrieval date,")
    print("none of them uses the 34x6 IC50 matrix as training or evaluation data for a")
    print("subtype-selectivity predictor; the computational hits cite it as an")
    print("experimental reference for docking or simulation work on individual subtypes.")
    print("The closest is 10.3390/ph18070940, which docks ten tetrastatin-derived peptides")
    print("against both alpha-v/beta-3 and alpha-5/beta-1 and cites this matrix for the RGD")
    print("reference value -- a two-subtype in silico comparison referenced to these data.")


if __name__ == "__main__":
    main()
