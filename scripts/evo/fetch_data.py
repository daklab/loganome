"""Download inputs for the evolutionary comparisons into data/evo/.

  compara/   Ensembl Compara 116 protein homologies (pairwise) for human and zebrafish
  pep/       proteomes for reciprocal-best-hit orthology of species absent from Compara
  ref/       light references (genome FASTA + index, GTF, exon table) for human (Ensembl 116, GRCh38) and
             mouse (Ensembl 102, GRCm38: recount3 aligned mouse to mm10)
  recount3/  GTEx junction counts (MM/RR/ID) and metadata per tissue; mouse SRA project metadata
usage: fetch_data.py [compara|pep|ref|gtex|mouse_meta|all]
"""
import re
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

E = "https://ftp.ensembl.org/pub"
S3 = "https://recount-opendata.s3.amazonaws.com"
D = Path("data/evo")
what = sys.argv[1] if len(sys.argv) > 1 else "all"


def get(url: str, out: Path):
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size > 0:
        return
    tmp = out.with_suffix(out.suffix + ".part")
    subprocess.run(["curl", "-sSfL", "--retry", "5", "-o", str(tmp), url], check=True)
    tmp.rename(out)


def s3_list(prefix: str, delimiter: str | None = None) -> list:
    keys, token = [], None
    while True:
        q = f"{S3}/?list-type=2&prefix={prefix}" + (f"&delimiter={delimiter}" if delimiter else "") + (f"&continuation-token={urllib.parse.quote(token)}" if token else "")
        x = urllib.request.urlopen(q, timeout=60).read().decode()
        keys += re.findall(r"<Key>([^<]+)</Key>", x) + re.findall(r"<Prefix>([^<]+)</Prefix>", x)[1:]
        m = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", x)
        if not m:
            return keys
        token = m.group(1)


import urllib.parse  # noqa: E402

if what in ("compara", "all"):
    for sp in ["homo_sapiens", "danio_rerio"]:
        get(f"{E}/release-116/tsv/ensembl-compara/homologies/{sp}/Compara.116.protein_default.homologies.tsv.gz", D / "compara" / f"{sp}.homologies.tsv.gz")

if what in ("pep", "all"):
    rr = {"xenopus_laevis_gca017654675v1": "rapid-release/species/Xenopus_laevis/GCA_017654675.1/ensembl/geneset/2022_01/Xenopus_laevis-GCA_017654675.1-2022_01-pep.fa.gz",
          "bubalus_bubalis": "rapid-release/species/Bubalus_bubalis/GCA_003121395.1/ensembl/geneset/2020_06/Bubalus_bubalis-GCA_003121395.1-2020_06-pep.fa.gz",
          "micropterus_salmoides_gca022435785v1": "rapid-release/species/Micropterus_salmoides/GCA_022435785.1/ensembl/geneset/2022_11/Micropterus_salmoides-GCA_022435785.1-2022_11-pep.fa.gz"}
    main = {"homo_sapiens": "Homo_sapiens.GRCh38", "xenopus_tropicalis": "Xenopus_tropicalis.UCB_Xtro_10.0",
            "bos_taurus": "Bos_taurus.ARS-UCD2.0", "oreochromis_niloticus": "Oreochromis_niloticus.O_niloticus_UMD_NMBU",
            "gallus_gallus": "", "anas_platyrhynchos": ""}
    for sp, path in rr.items():
        get(f"{E}/{path}", D / "pep" / f"{sp}.pep.fa.gz")
    for sp, stem in main.items():
        listing = urllib.request.urlopen(f"{E}/release-116/fasta/{sp}/pep/", timeout=60).read().decode()
        f = re.search(r'href="([^"]+\.pep\.all\.fa\.gz)"', listing).group(1)
        get(f"{E}/release-116/fasta/{sp}/pep/{f}", D / "pep" / f"{sp}.pep.fa.gz")

if what in ("ref", "all"):
    for sp, rel, asm in [("homo_sapiens", 116, "GRCh38"), ("mus_musculus", 102, "GRCm38")]:
        r = D / "ref" / sp
        listing = urllib.request.urlopen(f"{E}/release-{rel}/fasta/{sp}/dna/", timeout=60).read().decode()
        fa = re.search(rf'href="([^"]+\.{asm}\.dna\.primary_assembly\.fa\.gz)"', listing).group(1)
        get(f"{E}/release-{rel}/fasta/{sp}/dna/{fa}", r / "genome.fa.gz")
        gl = urllib.request.urlopen(f"{E}/release-{rel}/gtf/{sp}/", timeout=60).read().decode()
        gtf = re.search(rf'href="([^"]+\.{asm}\.{rel}\.gtf\.gz)"', gl).group(1)
        get(f"{E}/release-{rel}/gtf/{sp}/{gtf}", r / "genes.gtf.gz")
        if not (r / "genome.fa.fai").exists():
            subprocess.run(["bash", "-lc", f"cd {r} && gunzip -c genome.fa.gz > genome.fa && module load samtools/1.21 && samtools faidx genome.fa && rm genome.fa.gz"], check=True)
        if not (r / "exons.parquet").exists():
            from loganome import annotation as A
            A.read_exons(str(r / "genes.gtf.gz")).write_parquet(r / "exons.parquet")

if what in ("gtex", "all"):
    keys = s3_list("recount3/release/human/data_sources/gtex/junctions/") + s3_list("recount3/release/human/data_sources/gtex/metadata/")
    want = [k for k in keys if re.search(r"\.ALL\.(MM|RR|ID)\.gz$|gtex\.gtex\.[^/]+\.MD\.gz$|recount_qc\.[^/]+\.MD\.gz$", k)]
    print(len(want), "GTEx files", flush=True)
    with ThreadPoolExecutor(8) as ex:
        list(ex.map(lambda k: get(f"{S3}/{k}", D / "recount3" / "gtex" / Path(k).name), want))

if what in ("mouse_meta", "all"):
    keys = s3_list("recount3/release/mouse/data_sources/sra/metadata/")
    want = [k for k in keys if re.search(r"/sra\.sra\.[^/]+\.MD\.gz$", k)]
    print(len(want), "mouse SRA metadata files", flush=True)
    with ThreadPoolExecutor(16) as ex:
        list(ex.map(lambda k: get(f"{S3}/{k}", D / "recount3" / "mouse_meta" / Path(k).name), want))
print("done", what, flush=True)
