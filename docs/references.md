# Taxonomy / identity references

A reference lives under `<root>/refs` (default `~/.local/share/ampliconflow/refs`).
`ampflow refs taxonomy fetch <name>` downloads the ones with a stable direct URL into the
SINTAX FASTA + a vsearch UDB. `resolve` turns a name (or a path) into the file to use, and
`identity` records its sha256 so a release can name the reference it was built against.

`qc/marker.py` maps each marker to the reference it should use.

## References fetched by the tool

| name | marker | source |
|---|---|---|
| `gsr-full` | 16S | GSR-DB full length (identity use: no taxonomy is published) |
| `gsr-v1-v3`, `gsr-v3-v5`, `gsr-v4`, `gsr-v3-v4` | 16S | GSR-DB region references (sintax) |
| `silva` | 16S | SILVA 138.2 SSU Ref NR99 (sintax) |
| `gtdb` | 16S | GTDB bacterial 16S SSU representatives |
| `midori2-co1` | COI | MIDORI2 LONGEST CO1 (identity use: no lineage is published) |

## UNITE (ITS) — a manual step

UNITE has **no stable direct download URL**: its releases are behind a PlutoF DOI page that is
a JavaScript app, so `fetch` cannot retrieve it. `ampflow refs taxonomy fetch unite` refuses
and says so (`Reference(manual=True)`).

To set UNITE up, download it by hand:

1. Open the DOI page for the current release, e.g.
   <https://doi.plutof.ut.ee/doi/10.15156/BIO/3301229> ("UNITE general FASTA release for Fungi"),
   and download the `.tgz` (contains `sh_general_release_dynamic_<date>.fasta`).
2. Convert it to ampliconflow's sintax layout (headers are pipe-separated, not `>id;tax=...`):

   ```
   python3 tools/unite_to_sintax.py sh_general_release_<date>.tgz \
       ~/.local/share/ampliconflow/refs/unite.sintax.fasta
   ```

3. Build the vsearch UDB:

   ```
   vsearch --makeudb_usearch ~/.local/share/ampliconflow/refs/unite.sintax.fasta \
       --output ~/.local/share/ampliconflow/refs/unite.sintax.udb
   ```

Then `--marker ITS --taxonomy-ref unite --identity-ref unite` works.
