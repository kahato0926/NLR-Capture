import sys
import unittest
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.clean_genes_without_mrna import clean_gff_lines


class CleanGenesWithoutMrnaTest(unittest.TestCase):
    def test_removes_gene_branches_without_mrna_and_keeps_transcripts(self):
        source = [
            "##gff-version 3\n",
            "Chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=keep\n",
            "Chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=keep.1;Parent=keep\n",
            "Chr1\ttest\texon\t1\t50\t.\t+\t.\tID=keep.exon;Parent=keep.1\n",
            "Chr1\ttest\tCDS\t1\t20\t.\t+\t0\tID=shared;Parent=keep.1,drop.1\n",
            "Chr1\ttest\tgene\t200\t300\t.\t+\t.\tID=drop\n",
            "Chr1\ttest\texon\t200\t250\t.\t+\t.\tID=drop.exon;Parent=drop.1\n",
            "Chr1\ttest\tgene\t400\t500\t.\t+\t.\tID=direct_child\n",
            "Chr1\ttest\texon\t400\t450\t.\t+\t.\tParent=direct_child\n",
            "Chr1\ttest\tgene\t600\t700\t.\t+\t.\tID=generic_transcript\n",
            "Chr1\ttest\ttranscript\t600\t700\t.\t+\t.\tID=generic_transcript.1;Parent=generic_transcript\n",
            "Chr1\ttest\texon\t600\t650\t.\t+\t.\tParent=generic_transcript.1\n",
        ]

        cleaned, summary = clean_gff_lines(source)
        result = "".join(cleaned)

        self.assertIn("ID=keep\n", result)
        self.assertIn("ID=keep.1;Parent=keep\n", result)
        self.assertIn("ID=shared;Parent=keep.1\n", result)
        self.assertIn("ID=generic_transcript\n", result)
        self.assertNotIn("ID=drop", result)
        self.assertNotIn("drop.1", result)
        self.assertNotIn("ID=direct_child", result)
        self.assertEqual(summary, {"removed_genes": 2, "removed_features": 4})

    def test_preserves_fasta_section_without_parsing_sequence_as_gff(self):
        source = [
            "##gff-version 3\n",
            "Chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=keep\n",
            "Chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=keep.1;Parent=keep\n",
            "##FASTA\n",
            ">Chr1\n",
            "ACGT\n",
        ]

        cleaned, _ = clean_gff_lines(source)

        self.assertEqual(cleaned[-3:], source[-3:])

    def test_removes_orphan_parent_branches_and_keeps_valid_multi_parent(self):
        source = [
            "##gff-version 3\n",
            "Chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=keep\n",
            "Chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=keep.1;Parent=keep\n",
            "Chr1\ttest\texon\t1\t50\t.\t+\t.\tID=orphan;Parent=missing.1\n",
            "Chr1\ttest\tCDS\t1\t20\t.\t+\t0\tID=orphan.child;Parent=orphan\n",
            "Chr1\ttest\tCDS\t25\t40\t.\t+\t0\tID=shared;Parent=keep.1,missing.1\n",
        ]

        cleaned, _ = clean_gff_lines(source, remove_orphan_parents=True)
        result = "".join(cleaned)

        self.assertNotIn("ID=orphan;", result)
        self.assertNotIn("ID=orphan.child;", result)
        self.assertIn("ID=shared;Parent=keep.1\n", result)


if __name__ == "__main__":
    unittest.main()
