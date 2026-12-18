"""P12 acceptance tests using actual sequencing files and published outputs."""
import gzip
import json
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EXE = Path(os.environ.get("UNIDEX_TEST_EXECUTABLE", ROOT / "bin/unidex"))
ENV = dict(os.environ, UNIDEX_ROOT=str(ROOT))


def run(*args, check=True):
    p = subprocess.run([str(a) for a in args], cwd=ROOT, env=ENV,
                       text=True, capture_output=True)
    if check:
        assert p.returncode == 0, p.stdout + "\n" + p.stderr
    return p


def config(root, mode, **overrides):
    cfg = {
        "run": "p12_test", "mode": mode,
        "input": {"directory": str(root / "input")},
        "output": {"directory": str(root / "output"),
                   "write_failed": False, "write_unassigned": False},
        "processing": {"threads": 4, "batch_size": 16},
        "slack": {"enabled": False}, "dashboard": {"enabled": False},
    }
    if mode == "sciMETv3_Illumina":
        cfg["barcodes"] = {
            "index1": {"indexes": ["i7_TruLig_plate1"]},
            "index2": {"indexes": ["i5_Nex_plate1"]},
            "index3": {"indexes": ["tn5_scale_plate1"]},
        }
    else:
        cfg["barcodes"] = {
            "LIG": {"indexes": ["i7_TruLig_plate1"]},
            "TN5": {"indexes": ["tn5_scale_plate1"]},
        }
    for key, value in overrides.items():
        cfg[key].update(value)
    path = root / "run.json"
    path.write_text(json.dumps(cfg))
    return path


def first_seq(name):
    return (ROOT / "indexes" / (name + ".tsv")).read_text().splitlines()[1].split("\t")[1]


def test_f03_fixed_twenty_after_barcode(tmp_path):
    d = tmp_path / "input"
    d.mkdir()
    payload = "CCGTTCCGACGTCCGTT" * 4
    # Deliberately non-mosaic sequence immediately following the barcode.
    for stream, sequence in {
        "R1": "GCTTAGCG" * 8,
        "I1": first_seq("i7_TruLig_plate1"),
        "I2": first_seq("i5_Nex_plate1"),
        "R2": first_seq("tn5_scale_plate1") + "T" * 20 + payload,
    }.items():
        with gzip.open(d / f"Undetermined_S0_L001_{stream}_001.fastq.gz", "wt") as f:
            f.write(f"@read1\n{sequence}\n+\n{'I' * len(sequence)}\n")
    path = config(tmp_path, "sciMETv3_Illumina")
    run(EXE, "--run-config", path, "--execute", "--skip-calibration")
    candidates = list((tmp_path / "output").rglob("*R2*.fastq.gz"))
    assert len(candidates) == 1, candidates
    with gzip.open(candidates[0], "rt") as f:
        lines = f.read().splitlines()
    assert lines[1::4] == [payload]
    assert lines[3::4] == ["I" * len(payload)]


def make_ultima_inputs(root):
    d = root / "input"
    d.mkdir()
    lig = first_seq("i7_TruLig_plate1").translate(str.maketrans("ACGT", "TGCA"))[::-1]
    tn5 = first_seq("tn5_scale_plate1")
    sequence = ("AAGCAGAAGACGGCATACGAGAT" + lig
                + "GTGACTGGAGTTCAGAGTGTGCTCTTCCGATCT" + tn5
                + "AGATGTGTATAAGAGATAG" + "CCGTTCCGACGTCCGTT" * 5)
    for i in (1, 2):
        sam = root / f"{i}.sam"
        # First file has ordinary RG metadata, second has no RG.
        rg = "\tRG:Z:generic_rg" if i == 1 else ""
        sam.write_text("@HD\tVN:1.6\tSO:unsorted\n@RG\tID:generic_rg\tSM:test\n"
                       + f"read{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{sequence}\t"
                       + "I" * len(sequence)
                       + "\tRX:Z:ACGT\tZZ:i:123456\tXY:B:i,1,-2,3\tZF:f:1.5\tba:Z:inherited_collision"
                       + rg + "\n")
        run("samtools", "view", "-C", "--output-fmt-option", "no_ref=1",
            "-o", d / f"{i:03d}.cram", sam)
    return d


@pytest.mark.parametrize("fmt,selection,strategy", [
    ("bam", "none", "direct"),
    ("bam", "all", "direct"),
    ("cram", ["RG", "RX", "ZZ", "XY"], "direct"),
    ("cram", "all", "buffered_spool"),
    ("cram", "none", "direct"),
    ("bam", [], "direct"),
])
def test_f02_f05_combined(tmp_path, fmt, selection, strategy):
    make_ultima_inputs(tmp_path)
    path = config(tmp_path, "sciMET_ultima_UG100",
        input={"ultima": {"use_pcr_barcodes": False}},
        output={"format": fmt, "retain_input_tags": selection,
                "partition_by": [], "filename_template": "{run}.{extension}",
                "writer_management": {"strategy": strategy}})
    run(EXE, "--run-config", path, "--preflight-input")
    run(EXE, "--run-config", path, "--execute", "--skip-calibration")
    files = list((tmp_path / "output").rglob(f"*.{fmt}"))
    assert len(files) == 1, files
    records = [line.split("\t") for line in run("samtools", "view", files[0]).stdout.splitlines()]
    assert len(records) == 2, records
    seen_rg = 0
    for fields in records:
        # PCR identities must not contribute to the constructed read names.
        assert fields[0].split(":")[0].count("-") == 1, fields[0]
        tags = {tag[:2]: tag[3:] for tag in fields[11:]}
        assert tags["ba"] != "Z:inherited_collision"
        assert "bb" in tags
        expected = {"RX": "Z:ACGT", "ZZ": "i:123456", "XY": "B:i,1,-2,3", "ZF": "f:1.5"}
        for tag, value in expected.items():
            if selection == "all" or tag in selection:
                assert tags[tag] == value, tags
            else:
                assert tag not in tags, tags
        if "RG" in tags:
            assert tags["RG"] == "Z:generic_rg"
            seen_rg += 1
    assert seen_rg == (1 if selection == "all" or "RG" in selection else 0)


def test_f05_default_remains_vendor_discovery(tmp_path):
    make_ultima_inputs(tmp_path)
    path = config(tmp_path, "sciMET_ultima_UG100")

    discovered = json.loads(
        run(EXE, "--run-config", path, "--discover-input").stdout
    )

    assert discovered["group_count"] == 2
    assert discovered["ultima_discovery"] is not None
    assert discovered["ultima_discovery"]["unannotated_crams"] == 2

    # Discovery is not equivalent to execution readiness.
    rejected = run(
        EXE, "--run-config", path, "--execute",
        "--skip-calibration", check=False
    )
    assert rejected.returncode != 0
    assert "PCR" in rejected.stderr or "RG" in rejected.stderr
    assert not (tmp_path / "output").exists()

    # Where available, compare directly with the qualified P11 binary.
    baseline = os.environ.get("P11_REFERENCE_EXECUTABLE")
    baseline_root = os.environ.get("P11_REFERENCE_ROOT")

    if baseline and baseline_root:
        reference = subprocess.run(
            [baseline, "--run-config", str(path), "--discover-input"],
            cwd=baseline_root,
            env=dict(ENV, UNIDEX_ROOT=baseline_root),
            capture_output=True, text=True
        )
        assert reference.returncode == 0, reference.stderr
        assert json.loads(reference.stdout) == discovered


def test_f05_rejects_pcr_partition(tmp_path):
    path = config(tmp_path, "sciMET_ultima_UG100",
        input={"ultima": {"use_pcr_barcodes": False}},
        output={"partition_by": ["PCR"]})
    p = run(EXE, "--run-config", path, "--show-config", check=False)
    assert p.returncode != 0 and "PCR-dependent partition_by" in p.stderr


@pytest.mark.parametrize("optimized", [False, True])
def test_f05_fastq_without_pcr(tmp_path, optimized):
    make_ultima_inputs(tmp_path)
    path = config(tmp_path, "sciMET_ultima_UG100",
        input={"ultima": {"use_pcr_barcodes": False}},
        output={"format": "fastq", "partition_by": [],
                "filename_template": "{run}.{extension}",
                "writer_management": {"buffer_memory_mb": 512}},
        processing={"threads": 16 if optimized else 4,
                    "preserve_read_order": not optimized})
    run(EXE, "--run-config", path, "--execute", "--skip-calibration")
    files = list((tmp_path / "output").rglob("*.fastq.gz"))
    assert len(files) == 1, files
    with gzip.open(files[0], "rt") as handle:
        lines = handle.read().splitlines()
    assert len(lines) == 8, lines
    assert all(name.split(":")[0].count("-") == 1 for name in lines[0::4])


def test_f02_bam_input_to_cram(tmp_path):
    inputs = make_ultima_inputs(tmp_path)
    for cram in inputs.glob("*.cram"):
        run("samtools", "view", "-b", "-o", cram.with_suffix(".bam"), cram)
        cram.unlink()
    mode = json.loads((ROOT / "modes/sciMET_ultima_UG100.json").read_text())
    mode["name"] = "p12_generic_bam"
    mode["input"]["platform"] = "generic"
    mode["input"]["format"] = "bam"
    mode["input"].pop("ultima", None)
    mode["barcodes"].pop("PCR")
    mode["assignment"]["required_barcodes"].remove("PCR")
    mode["read_names"]["barcode_order"].remove("PCR")
    mode["output"]["alignment_tags"].pop("RG")
    custom = tmp_path / "p12_generic_bam.json"
    custom.write_text(json.dumps(mode))
    path = config(tmp_path, "p12_generic_bam",
        output={"format": "cram", "retain_input_tags": ["RX", "ZZ", "XY"],
                "partition_by": [], "filename_template": "{run}.{extension}"})
    cfg = json.loads(path.read_text())
    cfg["mode_file"] = str(custom)
    path.write_text(json.dumps(cfg))
    run(EXE, "--run-config", path, "--execute", "--skip-calibration")
    files = list((tmp_path / "output").rglob("*.cram"))
    assert len(files) == 1
    lines = run("samtools", "view", files[0]).stdout.splitlines()
    assert len(lines) == 2
    for line in lines:
        tags = {tag[:2]: tag[3:] for tag in line.split("\t")[11:]}
        assert tags["RX"] == "Z:ACGT"
        assert tags["ZZ"] == "i:123456"
        assert tags["XY"] == "B:i,1,-2,3"
        assert "ZF" not in tags and "RG" not in tags
