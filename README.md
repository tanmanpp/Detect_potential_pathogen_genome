# Detect potential pathogen genome pipeline

This repository provides a Python-based pathogen detection pipeline and a local
browser GUI for colleagues who are less familiar with command-line workflows.

## 1. Create the conda environments

Windows users should create this environment inside WSL. macOS/Linux users can
create it directly in their terminal.

```bash
conda env create -f environment.yml
conda env create -f environment.recentrifuge.yml
conda activate DPPP
```

The main pipeline environment is fixed as `DPPP`. It includes the Python
packages and command line tools used by the main workflow, including `seqkit`,
`minimap2`, `samtools`, `flye`, `kraken2`, `blast`, `pandas`, `openpyxl`,
`pysam`, and `colorama`.

Recentrifuge is installed in a separate environment named `DPPP-rcf`, because
it may require a newer Python version than the main pipeline environment.

### Prepare the 16S/23S reference bundle

The pre-mapping stage runs by default when target-genome mapping is enabled.
Prepare it once under `DPPP`. Download the bacterial and archaeal 16S and 23S
GenBank files from [NCBI RefSeq Targeted Loci](https://ftp.ncbi.nlm.nih.gov/refseq/TargetedLoci/)
and extract the [NCBI taxdump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz)
to a directory containing `nodes.dmp` and `names.dmp`.

```bash
python tools/rrna_screen.py --out rrna_ref \
  --ssu bacteria.16SrRNA.gbff.gz archaea.16SrRNA.gbff.gz \
  --lsu bacteria.23SrRNA.gbff.gz archaea.23SrRNA.gbff.gz
```

Use `--rrna_reference` for a different bundle and `--rrna_taxonomy` for an
existing taxdump. The default taxonomy location is `rrna_ref/taxonomy`.
Both indexes are built from `panel.fa`. BLAST uses a per-marker sequence ID
list against the shared database before applying its hit limit.

To migrate an existing DPPP reference without downloading the sequences again:

```bash
python tools/rrna_screen.py --from-reference rrna_ref --out rrna_ref_unified
# Pass --rrna_reference rrna_ref_unified to use the migrated bundle.
```
These are local references and are not tracked in Git.

The full taxdump can be reduced to the taxa used by the marker bundle and
the mapping panel. The subset keeps the original NCBI TaxIDs, names, and
ancestors, and verifies that the genus/family results match the full dump.
Build a subset in a new directory and point the pipeline at it:

```bash
python tools/subset_rrna_taxonomy.py --source /path/to/full-taxdump --out rrna_ref/taxonomy_subset
# Add --rrna_taxonomy rrna_ref/taxonomy_subset to the pipeline command.
```

When replacing marker references or adding mapping targets, rebuild the
subset from the full taxdump. For a custom panel, supply its `--bacteria`,
`--parasite`, and `--virus` directories to the subset command, or use the
full taxdump directly.

### Pipeline order and summary

Human removal → Flye → Kraken/Recentrifuge → **16S/23S separation and BLAST
classification** → target-genome mapping → VFDB. The new stage uses the
non-human FASTQ. Flye, Kraken/Recentrifuge and VFDB retain their existing
inputs. Mapping and the HTML summary read `04b_rrna/mapping_reads.fastq`
directly. After the summary is written, DPPP archives it as
`04b_rrna/mapping_reads.fastq.gz`. A run interrupted before archiving can
still have the plain FASTQ.

- The marker screen defaults to ≥200 bp and ≥85% identity in minimap2. It keeps
  continuous flanks ≥200 bp, preserves quality scores, and splits internal
  cuts into separate reads. The default is at most five trimming rounds
  followed by a verification scan (`--rrna_max_passes 6` counts all scans).
  If hits remain during verification, DPPP warns, records the number of
  affected fragments in `rrna_summary.json`, and retains them for mapping.
- BLAST assigns each saved marker fragment to the deepest shared rank
  (genus or family) among eligible hits within 98% of the best bitscore.
  Eligible hits cover ≥300 bp and ≥80% of the fragment at ≥95% identity,
  with E-value ≤1e-10. Conflicting or insufficient evidence is reported as
  unresolved.
- `04b_rrna/` contains the sequence, coordinate and classification outputs.
  `final_results/` carries the fragment taxonomy TSV and summary JSON. The
  HTML report shows configured mapping targets alongside observed marker taxa
  only when the target shares that genus or family TaxID. Mapping
  overlap is counted by original read ID, with flank IDs consolidated.
- For an explicit legacy mapping run, use `--skip_rrna`. When mapping is
  skipped, the stage does not run.

## 2. Start the browser GUI

On Windows, double-click `start_pipeline_web.bat`. It runs the WSL launcher
and opens the browser when this checkout is ready. You can also start it
manually from WSL, macOS, or Linux:

```bash
cd /mnt/d/YiLun/Detect_potential_pathogen_genome_for_publish
```

Then start the GUI from WSL, macOS, or Linux:

```bash
bash start_pipeline_web.sh
```

The shell script activates `DPPP` and creates both `DPPP` and `DPPP-rcf` from
their YAML files if they are missing.

Then open:

```text
http://127.0.0.1:8080
```

Keep the terminal open while jobs are running.

## 3. Command-line usage

Advanced users can still run the original command-line pipeline:

```bash
conda activate DPPP
python tools/Detect_potential_pathogen_pipeline.py \
  -i reads.fastq \
  -sid Sample_001 \
  -o output \
  --human_index /path/to/hg38.mmi \
  --rcf_env DPPP-rcf
```

## 4. Flye failure behavior

If Flye fails or does not produce a non-empty `assembly.fasta`, the pipeline no
longer stops. It continues with reads-based analyses and skips denovo-contig
Kraken/Recentrifuge and blastn analyses.

## 5. Output

Detect requires a user-selected output root. In Batch mode, pair each reads
file with its Sample ID. Each sample writes to:

```text
<selected detect output>/<sample_id>/
```

The final report and collected files are in:

```text
<selected detect output>/<sample_id>/final_results/
```

## 6. Windows notes

The Windows launcher requires WSL and Conda installed in the default Linux
distribution. Keep the launcher window open while the pipeline runs.
To troubleshoot startup, run the same server directly inside WSL:

```bash
cd /mnt/d/YiLun/Detect_potential_pathogen_genome_for_publish
bash start_pipeline_web.sh
```

After the server starts, open `http://127.0.0.1:8080` in the Windows browser.
