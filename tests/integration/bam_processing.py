"""Exercise BAM framing, spliced coverage and duplicate marking without external tools."""
import gzip
from pathlib import Path
from struct import pack, unpack_from
import subprocess
import sys
import tempfile
import zlib

exe = Path(sys.argv[1]).resolve()


def block(plain):
    compressor = zlib.compressobj(1, wbits=-15)
    data = compressor.compress(plain) + compressor.flush()
    return (bytes.fromhex("1f8b08040000000000ff060042430200")
            + pack("<H", len(data)+25) + data + pack("<II", zlib.crc32(plain), len(plain)))


def record(name, second, score=100, variant=False, nh=1):
    cigar = [(10, 0)] if second else [(6, 0), (3, 3), (4, 0)]
    pos, mate = (1098, 1021) if second else (1021, 1098)
    flag = 147 if second else 99
    body = pack("<iiIIiiii", 0, pos, len(name)+1, (flag << 16)+len(cigar), 10, 0, mate, 0)
    body += name.encode() + b"\0" + b"".join(pack("<I", (n << 4)+op) for n, op in cigar)
    body += b"\x11"*4 + (b"\x14" if variant and second else b"\x11") + bytes([40])*10
    body += b"RGZsample\0jMBc" + pack("<Ib", 1, -1) + b"NHC" + bytes([nh]) + b"ASi" + pack("<i", score)
    return pack("<I", len(body)) + body


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    header = b"BAM\1" + pack("<iii", 0, 1, 5) + b"chr1\0" + pack("<i", 2000)
    raw = header + b"".join(
        record(*args) for m in [False, True] for args in [
            ("z", m), ("a", m), ("b", m, 98, True), ("c", m, 80, False, 2)])
    # Tiny nonstandard block boundaries include partial record length fields.
    compressed = b"".join(block(raw[i:i+31]) for i in range(0, len(raw), 31)) + block(b"")
    (root / "test.bam").write_bytes(compressed)

    def run(*args, src="test.bam", ok=True, threads=4):
        p = subprocess.run([exe, "--runMode", "inputAlignmentsFromBAM", "--inputBAMfile", src,
                            "--runThreadN", str(threads), *args], cwd=root, capture_output=True, timeout=30)
        assert (p.returncode == 0) == ok, (args, p.stderr)

    def flags():
        data = gzip.decompress((root / "Processed.out.bam").read_bytes())
        assert data[:len(header)] == header
        off = len(header)
        result = []
        while off < len(data):
            result.append(bool(unpack_from("<H", data, off+18)[0] & 1024))
            off += 4 + unpack_from("<I", data, off)[0]
        assert off == len(data)
        return result

    run("--outWigType", "bedGraph", "--outWigNorm", "None")
    expect = "chr1\t1021\t1027\t3\nchr1\t1030\t1034\t3\nchr1\t1098\t1108\t3\n"
    assert (root / "Signal.Unique.str1.out.bg").read_text() == expect
    assert (root / "Signal.UniqueMultiple.str1.out.bg").read_text() == expect.replace("\t3\n", "\t3.5\n")
    assert (root / "Signal.Unique.str2.out.bg").read_text() == ""
    run("--outWigType", "wiggle", "read1_5p", "--outWigStrand", "Unstranded")
    assert (root / "Signal.Unique.str1.out.wig").read_text() == "variableStep chrom=chr1\n1022\t500000.00000\n"
    run("--bamRemoveDuplicatesType", "UniqueIdentical")
    assert flags() == [True, False, True, True]*2
    run("--bamRemoveDuplicatesType", "UniqueIdenticalNotMulti", "--bamRemoveDuplicatesMate2basesN", "1")
    assert flags() == [True, False, False, False]*2
    run("--outWigType", "bedGraph", "--outWigNorm", "unknown", ok=False)
    run("--bamRemoveDuplicatesType", "UniqueIdentical", "--limitBAMsortRAM", "8", ok=False)
    run("--bamRemoveDuplicatesType", "UniqueIdentical", src="Processed.out.bam", ok=False)
    (root / "bad.bam").write_bytes(compressed[:-37])
    run("--outWigType", "bedGraph", src="bad.bam", ok=False)
    (root / "bad.bam").write_bytes(compressed[:24] + bytes([compressed[24] ^ 1]) + compressed[25:])
    run("--outWigType", "bedGraph", src="bad.bam", ok=False)
    run("--outWigType", "bedGraph", src="missing.bam", ok=False)

    # A group spanning multiple pages, with long names, ties, multi-mappers,
    # and missing mates that shift pairing across the sort partitions.
    from random import Random
    ids = list(range(42001))
    Random(501).shuffle(ids)
    data = bytearray(header)
    for second in [False, True]:
        for i in ids:
            missing = i in (124, 24677, 39096)
            if missing and second:
                continue
            name = "region/" + ("lane-01.long-shared-substring." if i % 2 else "x") + str(i)
            r = bytearray(record(name, second, 80+i%11, i%5==2, 2 if i%31==1 else 1))
            if missing:
                r[18] |= 8
                r[28:32] = pack("<i", -1)
            data += r
    assert len(data) > 1 << 23
    big = root/"group.bam"
    big.write_bytes(b"".join(block(data[i:i+62000]) for i in range(0, len(data), 62000)) + block(b""))
    for policy in ["UniqueIdentical", "UniqueIdenticalNotMulti"]:
        args = ("--bamRemoveDuplicatesType", policy, "--bamRemoveDuplicatesMate2basesN", "1")
        run(*args, src=big.name, threads=1)
        expected = gzip.decompress((root/"Processed.out.bam").read_bytes())
        assert len(expected) == len(data)
        run(*args, src=big.name, threads=12)
        assert gzip.decompress((root/"Processed.out.bam").read_bytes()) == expected
