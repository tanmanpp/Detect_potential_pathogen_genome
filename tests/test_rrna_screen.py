import csv
import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from tools import generate_pipeline_summary_html as report
from tools import rrna_screen


def marker(tag, start, end, strand="+"):
    return ((50, end - start, end - start, f"{tag}|NR_test"), start, end, strand, tag, .98)


class RrnaScreenTests(unittest.TestCase):
    def test_iterative_clipping_keeps_independent_flanks_and_original_coordinates(self):
        with tempfile.TemporaryDirectory() as working:
            root = Path(working)
            reads = root / "reads.fastq"
            reads.write_text("@original\nAAACCCCCCTTTTGGGG\n+\nABCDEFGHIJKLMNOPQ\n"
                             "@unchanged\nATGC\n+\n!!!!\n", encoding="ascii")
            output = root / "outputs"
            output.mkdir()
            hit_calls = []
            def align(_, path, *args):
                ids = [header[1:] for header, *_ in rrna_screen.fastq_records(path)]
                hit_calls.append(ids)
                if len(hit_calls) == 1:
                    return {"original": {"16S":marker("16S",3,9)}}
                if len(hit_calls) == 2:
                    tail = next(header[1:] for header,seq,*_ in rrna_screen.fastq_records(path) if len(seq)==8)
                    return {tail: {"23S":marker("23S",0,4,"-")}}
                return {}
            with patch.object(rrna_screen,"best_marker_hits",side_effect=align):
                counts,index = rrna_screen.clean_fastq(reads,output,root,root,1,3,85,3,4)
            self.assertEqual([m for _,_,m in index],["16S","23S"])
            self.assertEqual(counts["mapping_parent_reads"],2)
            self.assertEqual(counts["mapping_fragments"],3)
            self.assertEqual(counts["screening_passes"],3)
            clean = output / "mapping_reads.fastq"
            self.assertEqual({(seq,qual) for _,seq,_,qual in rrna_screen.fastq_records(clean)},
                             {("ATGC","!!!!"),("AAA","ABC"),("GGGG","NOPQ")})
            original = clean.read_bytes()
            archive = rrna_screen.archive_mapping_reads(clean)
            self.assertFalse(clean.exists())
            self.assertEqual(gzip.decompress(archive.read_bytes()), original)
            with (output/"mapping_parents.tsv").open(newline="",encoding="utf-8") as handle:
                self.assertEqual([(row["original_read_id"],row["start_0"],row["end_exclusive"])
                                  for row in csv.DictReader(handle,delimiter="\t")],
                                 [("original","0","3"),("original","13","17")])
            with gzip.open(output/"rrna_fragments.fastq.gz","rt",encoding="utf-8") as handle:
                self.assertIn("AAAA\n+\nMLKJ\n",handle.read())

    def test_trim_limit_retains_and_counts_residual_fragment(self):
        with tempfile.TemporaryDirectory() as working:
            root = Path(working)
            reads = root / "reads.fastq"
            reads.write_text("@read\nAACCGGTT\n+\nIIIIIIII\n", encoding="ascii")

            def align(_, path, *args):
                header, *_ = next(rrna_screen.fastq_records(path))
                return {header[1:]: {"16S": marker("16S", 0, 1)}}

            with patch.object(rrna_screen, "best_marker_hits", side_effect=align):
                counts, fragments = rrna_screen.clean_fastq(reads, root, root, root, 1, 1, 85, 1, 6)
            self.assertEqual(len(fragments), 5)
            self.assertEqual(counts["screening_passes"], 6)
            self.assertEqual(counts["residual_marker_fragments"], 1)
            self.assertEqual([seq for _, seq, _, _ in
                              rrna_screen.fastq_records(root / "mapping_reads.fastq")], ["GTT"])

    def test_near_tied_genera_fall_back_to_family(self):
        ranks = {1:{"genus":11,"family":100},2:{"genus":22,"family":100}}
        hit = (500,99,.9,350,1)
        self.assertEqual(rrna_screen.classify([hit,(499,99,.9,350,2)],ranks)[:2],("family",100))
        self.assertEqual(rrna_screen.classify([hit,(450,99,.9,350,2)],ranks)[:2],("genus",11))
        self.assertEqual(rrna_screen.classify([hit]*200,ranks)[2],"near_best_hit_limit")

    def test_summary_labels_matching_targets_and_escapes_display_names(self):
        model = {"counts":{"marked_reads":2,"mapping_fragments":2},
                 "taxa":[{"marker":"16S","rank":"family","taxid":5,"taxon":"Family <x>","count":2}],
                 "mapping_targets":[{"category":"Bacteria","genome":"Organism_name","genus":3,"family":5,
                                     "genus_name":"Organism","family_name":"Family <x>","status":"resolved"},
                                    {"category":"Bacteria","genome":"Unmatched_genome","genus":8,"family":9,
                                     "genus_name":"Other","family_name":"Other family","status":"resolved"}]}
        rendered = report.render_rrna_section(model)
        self.assertIn("Family &lt;x&gt;",rendered)
        self.assertNotIn("Family <x>",rendered)
        self.assertIn("Organism_name",rendered)
        self.assertNotIn("Unmatched_genome",rendered)
        self.assertNotIn("後續 mapping 目標參考的分類群",rendered)
        self.assertIn("23S rRNA",rendered)
        self.assertEqual(rendered.count('<ul class="rrna-bars">'),1)
        self.assertEqual(rendered.count("<details><summary>查看詳細分類</summary>"),1)
        self.assertLess(rendered.index('class="rrna-bars"'),rendered.index("<details>"))
        self.assertLess(rendered.index("<details>"),rendered.index("Organism_name"))
        self.assertNotIn("<details open",rendered)
        self.assertIn("只到科",rendered)
        self.assertIn("2 · 100.0%",rendered)

    def test_chart_uses_all_marker_fragments_as_denominator(self):
        taxa = [{"rank":"genus","taxon":f"Genus {index}","count":2} for index in range(6)]
        taxa.extend([{"rank":"family","taxon":"Family","count":3},
                     {"rank":"unresolved","taxon":"","count":5}])
        rendered = report.render_rrna_bars(taxa,20)
        self.assertNotIn("Genus 5",rendered)
        self.assertIn("其他屬",rendered)
        self.assertIn("3 · 15.0%",rendered)
        self.assertIn("5 · 25.0%",rendered)


if __name__ == "__main__":
    unittest.main()
