"""End-to-end test that the VCF records are sorted by position where loci overlap.

optimized-streaming mode genotypes one locus at a time, so the records of a locus with several variants come out together.
Where another locus lies between those variants, its record has to be moved up.

Run from the repo root with:  python3 tests/e2e/vcf_order_tests.py -v
"""

import gzip
import json
import os
import unittest

from e2e_support import EndToEndTestCase, REPO_DIR


CATALOG = [
    {
        "LocusId": "SNV_AND_STR",
        "LocusStructure": "(A|T)AATC(CAG)*",
        "ReferenceRegion": ["chr1:2000-2001", "chr1:2005-2008"],
        "VariantType": ["SmallVariant", "Repeat"],
    },
    {
        "LocusId": "BETWEEN",
        "LocusStructure": "(AATC)*",
        "ReferenceRegion": "chr1:2001-2005",
        "VariantType": "Repeat",
    },
]


class VcfOrderTest(EndToEndTestCase):
    fixture_dir = os.path.join(REPO_DIR, "example", "input")
    reads = "variants.bam"

    def test_records_of_overlapping_loci_are_sorted(self):
        catalog = os.path.join(self.work_dir, "catalog.json")
        with open(catalog, "w") as f:
            json.dump(CATALOG, f)
        for mode in "seeking", "optimized-streaming":
            with self.subTest(mode=mode):
                plain = self.run_eh(mode, ["--analysis-mode", mode], catalog=catalog) + ".vcf"
                compressed = self.run_eh(f"{mode}.z", ["--analysis-mode", mode, "-z"], catalog=catalog) + ".vcf.gz"
                with open(plain) as f:
                    text = f.read()
                with gzip.open(compressed, "rt") as f:
                    self.assertEqual(f.read(), text)
                records = [line.split("\t") for line in text.splitlines() if not line.startswith("#")]
                self.assertEqual([(record[0], record[1]) for record in records],
                                 [("chr1", "2001"), ("chr1", "2001"), ("chr1", "2005")])
                self.assertIn("VARID=BETWEEN;", records[1][7] + ";")


if __name__ == "__main__":
    unittest.main()
