# Publication access

Two problems, kept apart: finding a paper, and reading it.

## Finding

`enrich/publications.py` finds papers through archive declarations, exact title search, and a
verified loose-title pass. That half works; the audit on 2026-11-10 found a paper for half of ten
studies and the misses were dominated by timeouts, not by inability to match.

## Reading

`enrich/access.py` answers a narrower question: where can this paper's full text be read without
touching a publisher page.

It asks, in order:

1. **Europe PMC core record** for the PMCID and whether the paper is in the open-access subset.
2. **PMC open-access JATS** (`/fullTextXML`), which returns structured XML with tables intact.
3. **Unpaywall** by DOI for repository and publisher copies.
4. **Semantic Scholar** `openAccessPdf` as a last open source.

Each source has its own timeout (15 s) and a failure is recorded in `failures` rather than raised, so
one slow index cannot cost the study. Results are deduplicated and ordered JATS, then PDF, then
landing page. `kind_for` inspects the URL, because Semantic Scholar sometimes returns a DOI resolver
in its PDF field and a DOI resolver is not a PDF.

```python
from ampliconflow.enrich.access import open_access_for  # or OpenAccessResolver / resolve
candidates = open_access_for(publication, email="you@example.edu")
```

## What it deliberately does not do

It does not authenticate, spoof a user agent, rotate IPs, or attempt to pass a bot challenge. Measured
on 2026-11-10: `sciencedirect.com`, `onlinelibrary.wiley.com` and `journals.asm.org` answer 403 to a
plain client, and `nature.com` returns a consent redirect. Getting past that requires the user's own
entitlement through sanctioned routes, which are not automated here:

- publisher TDM APIs (Elsevier key plus institutional token, Wiley TDM token, Springer Nature key);
- EZproxy rewriting with the institutional session, configured by the caller, not hard-coded;
- a headed browser profile the user logs into once, for sites where the entitlement exists but the
  client is fingerprinted.

Those belong to the caller because they carry the user's credentials and the user's obligations.

## Parsing, next

JATS is preferred because the tables arrive structured: a spot check on PMC9430930 gave one
`table-wrap` with 14 rows and 5 columns, ready to map to sample identifiers. PDF extraction is the
fallback and needs layout-aware tools (pdfplumber, camelot) plus a sanity check on recovered tables,
because a chemistry table read across the wrong column boundaries is worse than no table.

## Supplement tables

Two readers, tried in order: `pdfplumber` for layout, then the ruled-line text heuristic, then a
recorded "unread" entry. pdfplumber runs three strategies per page, because a printed table can be
bordered, ruled only horizontally (booktabs), or borderless; the default lines-only strategy finds
nothing on the last two.

Measured 2026-11-10 on a proposal PDF with real tables: 13 tables found across 20 pages, and cell
boundaries stay unreliable where the text strategy splits a header into fragments ("Ind", "ividu",
"al metal contribut"). No confidence score is attached, because a header-quality heuristic cannot tell
a fragment from a short real header, and a number that looks like knowledge is worse than none.

What this means in practice: in-article JATS tables are extracted exactly (9 of 9 across seven
papers), printed supplement tables are found but their columns may be malformed, and scanned tables
with no text layer yield nothing because no OCR is installed. The stored raw payload is what makes the
next step possible: a parser that reads a page and returns a table, one page at a time.
