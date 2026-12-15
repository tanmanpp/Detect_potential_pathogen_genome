"""Prepare/run the RefSeq 16S and 23S screen used before DPPP genome mapping."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path


MARKERS = ("16S", "23S")
GENOME_SUFFIXES = {".fa", ".fna", ".fasta", ".fas"}
TRANS = str.maketrans("ACGTRYMKSWBDHVNacgtrymkswbdhvn", "TGCAYRKMSWVHDBNtgcayrkmswvhdbn")


def text_input(path):
    return (gzip.open if path.suffix.lower() == ".gz" else open)(path, "rt", encoding="utf-8")


def fastq_records(path):
    with text_input(path) as source:
        while header := source.readline():
            sequence, plus, quality = (source.readline().rstrip("\r\n") for _ in range(3))
            if not header.startswith("@") or not header[1:].strip() or not plus.startswith("+") or len(sequence) != len(quality):
                raise ValueError(f"Invalid four-line FASTQ record in {path}")
            yield header.rstrip("\r\n"), sequence, plus, quality


def gbff_records(path):
    with text_input(path) as source:
        for line in source:
            if line.startswith("LOCUS"):
                accession, taxid, origin, sequence = None, None, False, []
            elif line.startswith("VERSION"):
                accession = line.split()[1]
            elif match := re.search(r'/db_xref="taxon:(\d+)"', line):
                taxid = int(match[1])
            elif line.startswith("ORIGIN"):
                origin = True
            elif line.startswith("//"):
                if accession and taxid and sequence:
                    yield accession, taxid, "".join(sequence).upper()
            elif origin:
                sequence.extend(re.findall(r"[a-z]+", line))


def reference_records(inputs):
    for marker, paths in inputs.items():
        for path in paths:
            for accession, taxid, sequence in gbff_records(path):
                yield marker, accession, taxid, sequence


def prepare_reference(output, records, threads, taxonomy=None):
    if output.exists():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(prefix=".rrna-ref-", dir=output.parent) as scratch:
        stage = Path(scratch) / "reference"
        stage.mkdir()
        ids_by_marker = {marker: {} for marker in MARKERS}
        with (stage / "panel.fa").open("w", encoding="ascii") as panel:
            for marker, accession, taxid, sequence in records:
                ids = ids_by_marker[marker]
                if accession in ids:
                    if ids[accession] != taxid:
                        raise ValueError(f"Conflicting taxid for {marker} {accession}")
                    continue
                ids[accession] = taxid
                panel.write(f">lcl|{marker}_{accession}\n{sequence}\n")
        for marker, ids in ids_by_marker.items():
            if not ids:
                raise ValueError(f"No {marker} GenBank reference records")
            (stage / f"{marker}.taxids.json").write_text(json.dumps(ids), encoding="utf-8")
            (stage / f"{marker}.seqids").write_text(
                "".join(f"lcl|{marker}_{accession}\n" for accession in ids), encoding="ascii")
        subprocess.run(["makeblastdb", "-in", "panel.fa", "-dbtype", "nucl", "-blastdb_version", "5",
                        "-parse_seqids", "-out", "panel"], cwd=stage, check=True)
        subprocess.run(["minimap2", "-x", "map-ont", "-t", str(threads), "-d",
                        "panel.mmi", "panel.fa"], cwd=stage, check=True)
        if taxonomy is not None and taxonomy.is_dir():
            shutil.copytree(taxonomy, stage / "taxonomy")
        stage.rename(output)


def legacy_reference_records(reference):
    taxids = {marker: json.loads((reference / f"{marker}.taxids.json").read_text(encoding="utf-8"))
              for marker in MARKERS}
    marker, accession, sequence = None, None, []
    with (reference / "panel.fa").open(encoding="ascii") as panel:
        for line in panel:
            if line.startswith(">"):
                if accession is not None:
                    yield marker, accession, taxids[marker][accession], "".join(sequence)
                marker, accession = line[1:].strip().split("|", 1)
                sequence = []
            else:
                sequence.append(line.strip())
    if accession is not None:
        yield marker, accession, taxids[marker][accession], "".join(sequence)


def validate_reference(reference, taxonomy):
    for path in (*(reference / name for name in ("panel.fa", "panel.mmi", "panel.ndb")),
                *(reference / f"{marker}.{suffix}"
                  for marker in MARKERS for suffix in ("taxids.json", "seqids")),
                taxonomy / "nodes.dmp", taxonomy / "names.dmp"):
        if not path.is_file() or not path.stat().st_size:
            raise FileNotFoundError(f"Missing or empty rRNA reference file: {path}. See README for rRNA setup.")


def best_marker_hits(reference, fastq, threads, min_bp, min_identity):
    command = ["minimap2", "-cx", "map-ont", "-N", "8", "-t", str(threads),
               str(reference / "panel.mmi"), str(fastq)]
    hits = defaultdict(dict)
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            fields = line.rstrip("\n").split("\t")
            read, _, start, end, strand, target = fields[:6]
            start, end = int(start), int(end)
            matches, columns = map(int, fields[9:11])
            if end - start < min_bp or not columns or 100 * matches < min_identity * columns:
                continue
            marker, accession = target.removeprefix("lcl|").split("_", 1)
            if marker not in MARKERS:
                raise ValueError(f"Unexpected rRNA reference marker: {target}")
            score = int(next(field[5:] for field in fields[12:] if field.startswith("AS:i:")))
            rank = (score, matches, end-start, f"{marker}|{accession}")
            previous = hits[read].get(marker)
            if previous is None or rank > previous[0]:
                hits[read][marker] = (rank, start, end, strand, marker, matches / columns)
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, command)
    return hits


def independent_hits(rows):
    selected = []
    for row in sorted(rows, reverse=True):
        _, start, end, *_ = row
        if not any(2 * (min(end, r[2]) - max(start, r[1])) >= min(end-start, r[2]-r[1]) for r in selected):
            selected.append(row)
    return sorted(selected, key=lambda row: row[1])


def flanks(length, intervals, minimum):
    cursor = 0
    for start, end in sorted(intervals):
        if not 0 <= start < end <= length:
            raise ValueError("rRNA alignment coordinates fall outside the FASTQ sequence")
        if start - cursor >= minimum:
            yield cursor, start
        cursor = max(cursor, end)
    if length - cursor >= minimum:
        yield cursor, length


def clean_fastq(fastq, output, temporary, ref, threads, min_bp, min_identity, min_flank, max_passes):
    current, ancestry = fastq, {}
    stats, marked, mapped_parents = Counter(), set(), set()
    marker_ids, emitted = [], set()
    with ExitStack() as stack:
        clean = stack.enter_context((output / "mapping_reads.fastq").open("w", encoding="utf-8"))
        parent_file = stack.enter_context((output / "mapping_parents.tsv").open("w", encoding="utf-8", newline=""))
        parents = csv.writer(parent_file, delimiter="\t")
        parents.writerow(("fragment_id","original_read_id","start_0","end_exclusive"))
        marker_file = stack.enter_context((output / "rrna_fragments.tsv").open("w", encoding="utf-8", newline=""))
        marker_table = csv.writer(marker_file, delimiter="\t")
        marker_table.writerow(("fragment_id","original_read_id","marker","start_0","end_exclusive",
                               "strand","reference","identity_pct","pass"))
        fragments = stack.enter_context(gzip.open(output / "rrna_fragments.fastq.gz", "wt", compresslevel=3))
        queries = {marker: stack.enter_context((temporary / f"{marker}.queries.fa").open("w", encoding="ascii"))
                   for marker in MARKERS}
        for pass_number in range(1, max_passes+1):
            hits = best_marker_hits(ref, current, threads, min_bp, min_identity)
            if hits and pass_number == max_passes:
                raise RuntimeError(f"16S/23S still detected after {max_passes-1} trim passes; increase --rrna_max_passes.")
            following = temporary / f"flanks-{pass_number}.fastq"
            next_ancestry = {}
            with following.open("w", encoding="utf-8") as spool:
                for header, sequence, plus, quality in fastq_records(current):
                    read = header[1:].split()[0]
                    original, offset = ancestry.get(read, (read,0))
                    if pass_number == 1:
                        stats["input_reads"] += 1
                        stats["input_bases"] += len(sequence)
                    found = independent_hits(hits.pop(read, {}).values())
                    if not found:
                        if read in emitted:
                            raise ValueError(f"Duplicate mapping read ID: {read}")
                        emitted.add(read)
                        clean.write(f"{header}\n{sequence}\n{plus}\n{quality}\n")
                        mapped_parents.add(original)
                        stats["mapping_fragments"] += 1
                        stats["mapping_bases"] += len(sequence)
                        if read in ancestry:
                            stats["saved_flanks"] += 1
                            parents.writerow((read, original, offset, offset+len(sequence)))
                        continue
                    marked.add(original)
                    for rank, a, b, strand, marker, identity in found:
                        fid = f"rrna_{len(marker_ids)+1}"
                        bases, scores = sequence[a:b], quality[a:b]
                        if strand == "-":
                            bases, scores = bases.translate(TRANS)[::-1], scores[::-1]
                        fragments.write(f"@{fid}\n{bases}\n+\n{scores}\n")
                        queries[marker].write(f">{fid}\n{bases}\n")
                        marker_ids.append((fid, original, marker))
                        marker_table.writerow((fid,original,marker,offset+a,offset+b,strand,rank[-1],round(100*identity,3),pass_number))
                    for start, end in flanks(len(sequence), ((r[1],r[2]) for r in found), min_flank):
                        coords = f"{original}:{offset+start}-{offset+end}"
                        name = "dppp_flank_" + hashlib.sha256(coords.encode()).hexdigest()[:32]
                        if name in next_ancestry:
                            raise ValueError(f"Duplicate flank for {original}")
                        next_ancestry[name] = original, offset+start
                        spool.write(f"@{name}\n{sequence[start:end]}\n+\n{quality[start:end]}\n")
            if hits:
                raise ValueError(f"Some rRNA alignment IDs were absent from {current}")
            if pass_number > 1:
                current.unlink()
            if not next_ancestry:
                following.unlink()
                break
            current, ancestry = following, next_ancestry
    stats["marked_reads"] = len(marked)
    stats["mapping_parent_reads"] = len(mapped_parents)
    stats["marked_reads_with_flanks"] = len(marked & mapped_parents)
    stats["screening_passes"] = pass_number
    return stats, marker_ids


def read_taxonomy(taxonomy):
    nodes = {}
    with (taxonomy / "nodes.dmp").open("rb") as rows:
        for row in rows:
            taxid, parent, rank, _ = row.split(b"\t|\t", 3)
            nodes[int(taxid)] = (int(parent), rank)
    return nodes


def taxon_levels(ids, nodes):
    levels = {}
    for taxid in ids:
        ranks = {}
        cursor = taxid
        while cursor in nodes and cursor != 1:
            parent, rank = nodes[cursor]
            if rank in (b"genus", b"family"):
                ranks[rank.decode()] = cursor
            if cursor == parent:
                break
            cursor = parent
        levels[taxid] = ranks
    return levels


def taxon_names(taxonomy, ids, species_names):
    display, species = {}, defaultdict(set)
    with (taxonomy / "names.dmp").open("rb") as rows:
        for row in rows:
            taxid, name, _, kind = row.split(b"\t|\t", 3)
            taxid = int(taxid)
            scientific = kind.startswith(b"scientific name")
            if scientific and taxid in ids:
                display[taxid] = name.decode()
            if name in species_names:
                species[(name, scientific)].add(taxid)
    return display, species


def mapping_reference_names(target_dirs):
    return [(category, path.stem) for category, folder in target_dirs.items()
            for path in sorted(folder.iterdir()) if path.is_file() and path.suffix.lower() in GENOME_SUFFIXES]


def target_species_query(name):
    return " ".join(name.split("_")[:2]).encode()


def target_genomes(target_dirs, taxonomy, nodes):
    references = mapping_reference_names(target_dirs)
    queries = {target_species_query(name) for category, name in references if category != "Virus"}
    _, species = taxon_names(taxonomy, set(), queries)
    result = []
    for category, name in references:
        target = {"category":category,"genome":name,"genus":None,"family":None,
                  "status":"outside_marker_scope" if category == "Virus" else "taxonomy_unresolved"}
        if category != "Virus":
            query = target_species_query(name)
            ranks = taxon_levels(species[query, True] or species[query, False], nodes)
            for rank in ("genus","family"):
                options = {record.get(rank) for record in ranks.values()}
                if len(options) == 1 and None not in options:
                    target[rank] = options.pop()
            if target["genus"] or target["family"]:
                target["status"] = "resolved"
        result.append(target)
    return result


def blast_marker(marker, reference, query, result, threads):
    if not query.stat().st_size:
        result.touch()
        return {}
    command = ["blastn", "-task", "megablast", "-word_size", "16", "-db", str(reference / "panel"),
               "-seqidlist", str(reference / f"{marker}.seqids"),
               "-query", str(query), "-num_threads", str(threads), "-evalue", "1e-10", "-perc_identity", "90",
               "-qcov_hsp_perc", "70", "-max_target_seqs", "200", "-max_hsps", "1",
               "-outfmt", "6 qseqid sseqid qlen qstart qend pident bitscore", "-out", str(result)]
    subprocess.run(command, check=True)
    taxids = json.loads((reference / f"{marker}.taxids.json").read_text(encoding="utf-8"))
    hits = defaultdict(list)
    with result.open(encoding="utf-8") as handle:
        for line in handle:
            qid, subject, length, start, end, identity, score = line.rstrip().split("\t")
            subject_marker, accession = subject.removeprefix("lcl|").split("_", 1)
            span = abs(int(end)-int(start))+1
            if subject_marker != marker or accession not in taxids:
                raise ValueError(f"Unexpected BLAST subject for {marker}: {subject}")
            hits[qid].append((float(score),float(identity),span/int(length),span,taxids[accession]))
    return hits


def classify(hits, levels):
    passing = [row for row in hits if row[1] >= 95 and row[2] >= .80 and row[3] >= 300]
    if not passing:
        return "unresolved", None, "no_qualifying_hit"
    cutoff = .98 * max(row[0] for row in passing)
    if len(hits) >= 200 and min(row[0] for row in hits) >= cutoff:
        return "unresolved", None, "near_best_hit_limit"
    near = [levels[row[4]] for row in passing if row[0] >= cutoff]
    for rank in ("genus","family"):
        options = {item.get(rank) for item in near}
        if len(options) == 1 and None not in options:
            return rank, options.pop(), "near_best_hits_agree"
    return "unresolved", None, "near_best_hits_disagree"


def screen(fastq, output, reference, taxonomy, target_dirs, threads, *, min_bp=200,
           min_identity=85, min_flank=200, max_passes=6):
    """Separate identified marker spans, classify them, and return mapping-ready reads."""
    validate_reference(reference, taxonomy)
    if min(min_bp, min_flank, threads) < 1 or not 0 < min_identity <= 100 or max_passes < 2:
        raise ValueError("Invalid rRNA screen thresholds")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".rrna-", dir=output) as scratch:
        temp = Path(scratch)
        stage = temp / "stage"
        stage.mkdir()
        stats, index = clean_fastq(fastq, stage, temp, reference, threads, min_bp, min_identity, min_flank, max_passes)
        hits = {marker: blast_marker(marker, reference, temp / f"{marker}.queries.fa",
                                    stage / f"{marker}.blast.tsv", threads) for marker in MARKERS}
        nodes = read_taxonomy(taxonomy)
        levels = taxon_levels({row[4] for data in hits.values() for rows in data.values() for row in rows}, nodes)
        targets = target_genomes(target_dirs, taxonomy, nodes)
        classified = [(fid,parent,marker,*classify(hits[marker].get(fid, ()),levels))
                      for fid,parent,marker in index]
        ids = {taxid for _,_,_,_,taxid,_ in classified if taxid}
        ids.update(target[rank] for target in targets for rank in ("genus","family") if target[rank])
        names, _ = taxon_names(taxonomy, ids, set())
        for target in targets:
            for rank in ("genus","family"):
                target[f"{rank}_name"] = names.get(target[rank], "")
        counts = Counter((marker,rank,taxid or 0) for _,_,marker,rank,taxid,_ in classified)
        with (stage / "rrna_taxonomy.tsv").open("w",encoding="utf-8",newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("fragment_id","original_read_id","marker","rank","taxid","taxon","status"))
            writer.writerows((fid,parent,marker,rank,taxid or "",names.get(taxid,""),status)
                             for fid,parent,marker,rank,taxid,status in classified)
        (stage / "rrna_summary.json").write_text(json.dumps(
            {"counts":dict(stats),"taxa":[{"marker":m,"rank":rank,"taxid":taxid,"taxon":names.get(taxid,""),"count":n}
                                        for (m,rank,taxid),n in sorted(counts.items())],
             "mapping_targets":targets,"thresholds":{"marker_bp":min_bp,"marker_identity_pct":min_identity,
                 "min_flank_bp":min_flank,"blast_min_bp":300,"blast_identity_pct":95,
                 "blast_fragment_coverage_pct":80,"near_best_bitscore_pct":98,"max_targets":200}},
            ensure_ascii=False, indent=2),encoding="utf-8")
        for path in sorted(stage.iterdir(), key=lambda p: p.name == "rrna_summary.json"):
            path.replace(output / path.name)
    return output / "mapping_reads.fastq"


def archive_mapping_reads(fastq):
    archive = fastq.with_suffix(".fastq.gz")
    with tempfile.TemporaryDirectory(prefix=".mapping-archive-", dir=fastq.parent) as scratch:
        staged = Path(scratch) / archive.name
        with fastq.open("rb") as source, gzip.open(staged, "wb", compresslevel=3) as destination:
            shutil.copyfileobj(source, destination)
        staged.replace(archive)
    fastq.unlink()
    return archive


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ssu", type=Path, nargs="+", help="Bacterial and archaeal RefSeq 16S GenBank files")
    parser.add_argument("--lsu", type=Path, nargs="+", help="Bacterial and archaeal RefSeq 23S GenBank files")
    parser.add_argument("--from-reference", type=Path, help="Migrate an older DPPP rRNA reference bundle")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    if args.from_reference and not (args.ssu or args.lsu):
        prepare_reference(args.out.resolve(), legacy_reference_records(args.from_reference),
                          args.threads, args.from_reference / "taxonomy")
    elif not args.from_reference and args.ssu and args.lsu:
        prepare_reference(args.out.resolve(), reference_records({"16S": args.ssu, "23S": args.lsu}), args.threads)
    else:
        parser.error("Supply both --ssu and --lsu, or supply --from-reference")


if __name__ == "__main__":
    main()
