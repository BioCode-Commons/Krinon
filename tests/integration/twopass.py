"""A novel splice junction must become searchable on the second pass."""
from pathlib import Path
import random
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    def run(*args, ok=True):
        p = subprocess.run([exe, *map(str, args)], cwd=root, capture_output=True, timeout=60)
        assert (p.returncode == 0) == ok, (args, p.stderr)
        return p.stderr

    g = "".join(random.Random(41).choices("ACGT", k=12000))
    g = g[:2000] + "GT" + g[2002:5998] + "AG" + g[6000:]
    (root / "genome.fa").write_text(">chr1\n" + g + "\n")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10)
    index = root / "GenomeDir"
    subprocess.run([exe.with_name("krinon-build-search-extension"), "--genomeDir", index,
                    "--kmer-bases", "5"], cwd=root, check=True, capture_output=True, timeout=60)
    original = {f.name: f.read_bytes() for f in index.iterdir() if f.is_file()}
    reads = [g[2000-n:2000]+g[6000:6100-n] for n in [50, 47, 45, 41, 3]]
    reads.append(reads[-1].translate(str.maketrans("ACGT", "TGCA"))[::-1])
    (root / "reads.fq").write_text("".join(f"@q{i}\n{s}\n+\n{'I'*len(s)}\n" for i,s in enumerate(reads)))
    common = ["--readFilesIn", "reads.fq", "--outSAMunmapped", "Within", "--runThreadN", 3,
              "--outSAMorder", "PairedKeepInputOrder"]
    args = [*common, "--seed-backend", "star", "--window-backend", "star", "--stitch-backend", "star"]
    def align(prefix, *extra, krinon=False):
        log = run(*(common if krinon else args), "--outFileNamePrefix", prefix, *extra)
        if krinon:
            assert b"mapping_backends seed=krinon window=krinon stitch=krinon" in log, log
            passes = 2 if "--twopassMode" in extra else 1
            assert log.count(b"KRINON_SEED_REVERSE requested=") == passes, log
        return [row for row in (root / (prefix+"Aligned.out.sam")).read_text().splitlines()
                if not row.startswith("@")]

    plain = align("a.")
    gen=["--runMode","genomeGenerate","--genomeFastaFiles","genome.fa",
         "--genomeSAindexNbases",5,"--genomeChrBinNbits",10,"--genomeDir"]
    run(*gen,"limited","--limitGenomeGenerateRAM",300000,"--genomeSAsparseD",1)
    assert original["index.sa"]==(root/"limited/index.sa").read_bytes()
    run(*gen,"small","--limitGenomeGenerateRAM",1000,ok=False)
    run(*gen,"sparse","--genomeSAsparseD",2,ok=False)
    run(*gen,"short","--genomeSuffixLengthMax",64)
    run(*args,"--genomeDir","short",ok=False)
    run(*gen,"bounded","--genomeSuffixLengthMax",160)
    assert plain==align("bounded.","--genomeDir","bounded")
    sizes=[len(original[f]) for f in ("reference.bin","index.sa")]
    assert plain==align("sizes.","--genomeFileSizes",*sizes)
    run(*args,"--genomeFileSizes",*sizes[:1],1,ok=False)
    assert plain == align("nosj.", "--outSJtype", "None")
    assert not (root/"nosj.SJ.out.tab").exists()
    assert plain == align("unique.", "--outSJfilterReads", "Unique",
                          "--outSJfilterCountUniqueMin", -1, 5, 5, 5,
                          "--outSJfilterCountTotalMin", -1, 5, 5, 5)
    assert not (root/"unique.SJ.out.tab").read_bytes()
    blocked = align("short.", "--alignIntronMax", 2500, "--seedMapMin", 6)
    assert all("4000N" not in r for r in blocked)
    strict = align("strict.", "--outFilterScoreMin", 200)
    assert all(int(row.split("\t")[1]) & 4 for row in strict)
    scored = align("score.", "--scoreGap", -3)
    score = lambda r: int(r.split("AS:i:")[1].split()[0])
    assert score(scored[0]) == score(plain[0])-3
    for bad in (["--outFilterMismatchNoverReadLmax","nan"],["--outFilterMultimapNmax",0],
                ["--alignEndsType","other"],["--outSJfilterOverhangMin",0,0,0]):
        run(*args, *bad, ok=False)
    two = align("b.", "--twopassMode", "Basic", "--twopass1readsN", 4,
                "--sjdbOverhang", 99, "--sjdbInsertSave", "All")
    assert len(two) == 6
    # Only the first four reads support this junction directly. Both short
    # anchors need the updated suffix array and search tables on pass two.
    native = align("native.", "--twopassMode", "Basic", "--twopass1readsN", 4,
                   "--sjdbOverhang", 99, krinon=True)
    assert native == two
    for table in ("_STARpass1/SJ.out.tab", "SJ.out.tab"):
        assert (root / ("native." + table)).read_bytes() == (root / ("b." + table)).read_bytes()
    assert two==align("bcap.","--genomeDir","bounded","--twopassMode","Basic","--twopass1readsN",4,
                      "--sjdbOverhang",99,"--sjdbInsertSave","All")
    assert two==align("bload.","--genomeDir","bcap._STARgenome")
    def replay(prefix, *extra):
        return sorted(align(prefix, "--outSAMorder", "Paired", "--outFilterType", "BySJout", *extra))
    assert replay("held.") == sorted(plain)
    suppressed = replay("reject.", "--outSJfilterOverhangMin", -1, -1, -1, -1)
    assert len(suppressed) == len(reads)
    assert all("4000N" not in row for row in suppressed)
    assert not (root / "reject.SJ.out.tab").read_bytes()
    assert replay("annotated.", "--twopassMode", "Basic", "--twopass1readsN", 4,
                  "--sjdbOverhang", 99) == sorted(two)
    run(*args, "--outFilterType", "BySJout", ok=False)
    run(*args, "--outSAMorder", "Paired", "--outFilterType", "BySJout", "--outSJtype", "None", ok=False)
    pass1 = root / "b._STARpass1"
    assert not list(pass1.glob("Aligned*"))
    assert (pass1 / "SJ.out.tab").read_text().split()[:7] == ["chr1","2001","6000","1","1","0","4"]
    assert (root / "b.SJ.out.tab").read_text().split()[:7] == ["chr1","2001","6000","1","1","1","6"]
    assert all("3M4000N97M" in row for row in two[-2:])
    assert all("3M4000N97M" not in row for row in plain[-2:])
    assert two == align("c.", "--genomeDir", "b._STARgenome")
    assert two == align("d.", "--sjdbFileChrStartEnd", pass1 / "SJ.out.tab", "--sjdbOverhang", 99)
    assert two == align("direct.", "--sjdbFileChrStartEnd", pass1 / "SJ.out.tab",
                        "--sjdbOverhang", 99, krinon=True)
    (root / "empty-junctions.fq").write_text("@r\n" + g[100:200] + "\n+\n" + "I"*100 + "\n")
    assert align("e.", "--twopassMode", "Basic", "--readFilesIn", "empty-junctions.fq") == \
        align("f.", "--readFilesIn", "empty-junctions.fq")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10, "--genomeDir", "rebuild",
        "--sjdbOverhang", 99, "--sjdbFileChrStartEnd", pass1 / "SJ.out.tab")
    assert two == align("g.", "--genomeDir", "rebuild")
    for file in ("reference.bin", "index.sa", "sjdbInfo.txt", "sjdbList.out.tab"):
        assert (root / "rebuild" / file).read_bytes() == (root / "b._STARgenome" / file).read_bytes(), file
    assert original == {f.name: f.read_bytes() for f in index.iterdir() if f.is_file()}
    run(*args, "--twopass1readsN", 3, ok=False)
    run(*args, "--twopassMode", "Basic", "--twopass1readsN", 0, ok=False)
    run(*args, "--sjdbFileChrStartEnd", "missing.tab", ok=False)
    # SJ.out.tab accepts a one-base intron. Use padding beyond both chromosome ends to keep
    # adjacent chromosomes separate.
    (root / "edge.tab").write_text(
        "chr1\t1\t1\t0\nchr1\t21\t201\t1\nchr1\t11000\t11970\t2\nchr1\t12000\t12000\t0\n")
    edge = ["--sjdbFileChrStartEnd", "edge.tab", "--sjdbOverhang", 99]
    align("edges.", *edge, "--sjdbInsertSave", "All")
    run("--runMode", "genomeGenerate", "--genomeFastaFiles", "genome.fa",
        "--genomeSAindexNbases", 5, "--genomeChrBinNbits", 10, "--genomeDir", "edge", *edge)
    for file in ("reference.bin", "sjdbInfo.txt", "sjdbList.out.tab"):
        assert (root / "edge" / file).read_bytes() == (root / "edges._STARgenome" / file).read_bytes()
    assert align("h.", "--genomeDir", "edge") == align("i.", "--genomeDir", "edges._STARgenome")
    (root / "reversed.tab").write_text("chr1\t12\t11\t0\n")
    run(*args, "--sjdbFileChrStartEnd", "reversed.tab", "--sjdbOverhang", 99, ok=False)

    # Duplicate part of chr1 and add one independent chromosome. Filtering
    # changes the emitted alignments, leaving the persisted index untouched.
    novel="".join(random.Random(49).choices("ACGT",k=2048))
    (root/"added.fa").write_text(">copy\n"+g[:1000]+"\n>extra\n"+novel+"\n")
    samples=[g[100:200],g[3000:3100],novel[300:400],"N"*100]
    (root/"panel.fq").write_text("".join(f"@p{i}\n{s}\n+\n{'I'*100}\n" for i,s in enumerate(samples)))
    panel=["--genomeFastaFiles","added.fa","--readFilesIn","panel.fq"]
    extended=align("panel.",*panel)
    assert len(extended)==5
    assert extended == align("native-panel.", *panel, "--twopassMode", "Basic", krinon=True)
    assert extended==align("panel2.",*panel,"--twopassMode","Basic")
    any_added=align("any.",*panel,"--outSAMfilter","KeepAllAddedReferences")
    assert [r.split("\t")[2] for r in any_added]==["copy","extra","*"]
    assert "\tNH:i:1\tHI:i:1\t" in any_added[0] and int(any_added[0].split()[1])==0
    only_added=align("only.",*panel,"--outSAMfilter","KeepOnlyAddedReferences")
    assert only_added==any_added[1:]
    run(*args,"--genomeFastaFiles","genome.fa",ok=False)
    run(*args,"--outSAMfilter","KeepAllAddedReferences",ok=False)
    assert original == {f.name:f.read_bytes() for f in index.iterdir() if f.is_file()}

    # Reference transformations must move annotations as well as bases.
    (root/"models.gtf").write_text("".join(
        f'chr1\tgen\texon\t{begin}\t{end}\t.\t{strand}\t.\tgene_id "{name}"; transcript_id "{name}";\n'
        for name,strand,begin,end in [("p","+",1901,2000),("p","+",6001,6100),
                                      ("m","-",401,420),("m","-",601,620)]))
    build=["--runMode","genomeGenerate","--genomeFastaFiles","genome.fa",
           "--genomeSAindexNbases",5,"--genomeChrBinNbits",10,
           "--sjdbGTFfile","models.gtf","--sjdbOverhang",99]
    (root/"changes.vcf").write_text(
        f"chr1\t101\t.\t{g[100]}\t{g[100]}CG\t.\tPASS\t.\tGT\t1|0\n"
        f"chr1\t501\t.\t{g[500:503]}\t{g[500]}\t.\tPASS\t.\tGT\t0|1\n")
    change=["--genomeTransformVCF","changes.vcf","--genomeTransformType"]
    assert two == align("native-gtf.", "--sjdbGTFfile", "models.gtf", "--sjdbOverhang", 99,
                        krinon=True)
    run(*build,"--genomeDir","dip",*change,"Diploid")
    assert (root/"dip/chrNameLength.txt").read_text().splitlines()==["chr1_h1\t12002","chr1_h2\t11998"]
    assert (root/"dip/transformGenomeBlocks.tsv").read_text().splitlines()==[
        "4\t-1","0\t101\t0","103\t11899\t101","12288\t501\t0","12789\t11497\t503"]
    rows=(root/"dip/sjdbList.fromGTF.out.tab").read_text()
    assert "chr1_h1\t2003\t6002\t+" in rows and "chr1_h2\t1999\t5998\t+" in rows
    run(*build,"--genomeDir","hap",*change,"Haploid")
    assert (root/"hap/chrNameLength.txt").read_text()=="chr1\t12000\n"
    report=["--genomeTransformOutput","SAM","SJ","Quant","--quantMode","GeneCounts"]
    for name in ("dip","hap"):
        prefix=name+"."
        rows=align(prefix,"--genomeDir",name,*report)
        assert len(rows)==len(reads) and all(row.split()[2]=="chr1" for row in rows)
        assert all("NH:i:1" in row and "4000N" in row for row in rows)
        assert (root/(prefix+"SJ.out.tab")).read_text().split()[:7]==["chr1","2001","6000","1","1","1","6"]
        assert "p\t6\t5\t1" in (root/(prefix+"ReadsPerGene.out.tab")).read_text()
        assert rows==align(prefix+"two.","--genomeDir",name,*report,"--twopassMode","Basic")
    # The inserted sequence and the corresponding deletion each cross one alignment block.
    seqs=[g[50:101]+"CG"+g[101:148],g[450:501]+g[503:552]]
    (root/"changes.fq").write_text("".join(f"@r{i}\n{s}\n+\n{'I'*100}\n" for i,s in enumerate(seqs)))
    mapped=align("indel.","--genomeDir","hap","--readFilesIn","changes.fq","--genomeTransformOutput","SAM")
    assert [line.split()[5] for line in mapped]==["51M2I47M","51M2D49M"]
    run(*args,"--genomeDir","dip","--genomeTransformOutput","Quant",ok=False)
    run(*args,"--genomeTransformOutput","SAM",ok=False)
    run(*build,"--genomeDir","tx","--genomeType","Transcriptome")
    minus=(g[400:420]+g[600:620]).translate(str.maketrans("ACGT","TGCA"))[::-1]
    assert (root/"tx/transcriptSequences.fasta").read_text().splitlines()==[
        ">p",g[1900:2000]+g[6000:6100],">m",minus]
    run(*build,"--genomeDir","bad","--genomeTransformType","Haploid",ok=False)
    (root/"changes.vcf").write_text(f"chr1\t1\t.\t{g[0]}\tT\t.\tPASS\t.\tGT\t0/1\n")
    run(*build,"--genomeDir","bad",*change,"Diploid",ok=False)
