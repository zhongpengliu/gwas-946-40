import io
import tempfile
import unittest
from pathlib import Path
from workflow.scripts.stage01.filter_chrom import convert
from workflow.scripts.stage01.merge_raw import merge


class ParallelRawTest(unittest.TestCase):
    def test_ids(self):
        header = b"##contig=<ID=Chr1,length=100>\n#CHROM\n"
        row = b"Chr1\t9\told\tC\tA\t.\tPASS\t.\tGT:DP\t0/1:20\n"
        keep, num = io.BytesIO(), io.BytesIO()
        src = header + row.replace(b"PASS", b"bad") + row + row.replace(b"PASS", b".")
        self.assertEqual(convert(io.BytesIO(src), keep, num, b"Chr1", {b"Chr1":b"1"}), (1,1,1))
        expected = header + row.replace(b"old",b"Chr1__9_2") + row.replace(b"old",b"Chr1__9_3").replace(b"PASS",b".")
        self.assertEqual(keep.getvalue(),expected)
        self.assertEqual(num.getvalue(),expected.replace(b"ID=Chr1,",b"ID=1,").replace(b"Chr1\t", b"1\t"))
        with self.assertRaises(ValueError):
            convert(io.BytesIO(row + row.replace(b"9", b"8")),keep,num,b"Chr1",{b"Chr1":b"1"})

    def test_merge(self):
        with tempfile.TemporaryDirectory() as temp:
            d = Path(temp)
            mapping = [("Chr1","1"), ("Chr2","2")]
            head = b"\x6c\x1b\x01"
            for chrom, n in mapping:
                (d/(chrom+".fam")).write_bytes(b"a a 0 0 0 -9\n")
                (d/(chrom+".bed")).write_bytes(head+bytes([int(n)]))
                (d/(chrom+".bim")).write_text(n+"\tx\t0\t10\tG\tA\n")
                (d/(chrom+".counts")).write_text("1\t0\t3\n")
            merge(d,str(d/"out"),mapping,d/"counts")
            self.assertEqual((d/"out.bed").read_bytes(),head+b"\x01\x02")
            self.assertEqual((d/"counts").read_text().splitlines()[1],"2\t0\t6")
            (d/"Chr2.fam").write_bytes(b"b b 0 0 0 -9\n")
            with self.assertRaises(ValueError):
                merge(d,str(d/"bad"),mapping,d/"other")
