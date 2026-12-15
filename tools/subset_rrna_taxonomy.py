"""Keep the NCBI taxonomy needed by a DPPP marker bundle and mapping panel."""
import argparse
import json
from pathlib import Path
import tempfile

from rrna_screen import (MARKERS, mapping_reference_names, read_taxonomy, target_genomes,
                         target_species_query, taxon_levels, taxon_names)


def retain_ancestors(seeds, nodes):
    retained = set()
    for taxid in seeds:
        while taxid in nodes and taxid not in retained:
            retained.add(taxid)
            taxid = nodes[taxid][0]
    return retained


def write_subset(source, destination, retained):
    with source.open("rb") as original, destination.open("wb") as output:
        for row in original:
            if int(row.split(b"\t", 1)[0]) in retained:
                output.write(row)


def build_subset(source, output, reference, panel):
    if output.exists():
        raise FileExistsError(output)
    nodes = read_taxonomy(source)
    marker_ids = {taxid for marker in MARKERS for taxid in json.loads(
        (reference / f"{marker}.taxids.json").read_text(encoding="utf-8")).values()}
    queries = {target_species_query(name) for category, name in mapping_reference_names(panel)
               if category != "Virus"}
    _, species = taxon_names(source, set(), queries)
    target_ids = {taxid for ids in species.values() for taxid in ids}
    retained = retain_ancestors(marker_ids | target_ids | {1}, nodes)
    original_levels = taxon_levels(marker_ids, nodes)
    original_targets = target_genomes(panel, source, nodes)
    display_ids = {taxid for ranks in original_levels.values() for taxid in ranks.values()}
    display_ids.update(target[rank] for target in original_targets for rank in ("genus", "family") if target[rank])
    original_names, _ = taxon_names(source, display_ids, set())
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".taxdump-", dir=output.parent) as work:
        stage = Path(work) / "subset"
        stage.mkdir()
        for name in ("nodes.dmp", "names.dmp"):
            write_subset(source / name, stage / name, retained)
        subset_nodes = read_taxonomy(stage)
        subset_names, _ = taxon_names(stage, display_ids, set())
        if (taxon_levels(marker_ids, subset_nodes) != original_levels
                or target_genomes(panel, stage, subset_nodes) != original_targets
                or subset_names != original_names):
            raise ValueError("Subset changed an rRNA lineage, display name or mapping target")
        (stage / "subset_manifest.json").write_text(json.dumps({
            "source": str(source), "marker_taxids": len(marker_ids),
            "marker_taxids_missing_from_source": sorted(marker_ids - nodes.keys()),
            "retained_nodes": len(retained), "mapping_targets": original_targets,
        }, ensure_ascii=False, indent=2), encoding="utf-8")
        stage.rename(output)


def main():
    project = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Full NCBI taxdump directory")
    parser.add_argument("--out", type=Path, required=True, help="New directory for trimmed taxonomy")
    parser.add_argument("--reference", type=Path, default=project / "rrna_ref")
    for category in ("Bacteria", "Parasite", "Virus"):
        parser.add_argument(f"--{category.lower()}", type=Path, default=project / category)
    args = parser.parse_args()
    panel = {category: getattr(args, category.lower()) for category in ("Bacteria", "Parasite", "Virus")}
    build_subset(args.source.resolve(), args.out.resolve(), args.reference.resolve(), panel)


if __name__ == "__main__":
    main()
