import gzip
import json
from test_p12_features import ROOT, EXE, run, config, first_seq


def test_progress_completion(tmp_path):
    d=tmp_path / "input"
    d.mkdir()
    for stream, seq in {"R1":"GCTTAGCG"*8,"I1":first_seq("i7_TruLig_plate1"),
                        "I2":first_seq("i5_Nex_plate1"),
                        "R2":first_seq("tn5_scale_plate1")+"T"*20+"CCGTTCCGACGTCCGTT"*4}.items():
        with gzip.open(d / f"Undetermined_S0_L001_{stream}_001.fastq.gz","wt") as f:
            f.write(f"@read1\n{seq}\n+\n{'I'*len(seq)}\n")
    path=config(tmp_path,"sciMETv3_Illumina")
    cfg=json.loads(path.read_text())
    cfg["progress"]={"enabled":True,"interval_seconds":1}
    path.write_text(json.dumps(cfg))
    run(EXE,"--run-config",path,"--execute","--skip-calibration")
    output=tmp_path / "output"
    final=json.loads((output / "_unidex_progress.json").read_text())
    report=json.loads((output / "_unidex_execution_summary.json").read_text())
    assert final["status"]=="completed"
    for k in ("physical_bundles","assigned_bundles","written_bundles","written_records"):
        assert final[k]==report[k]
    assert final["input_groups_completed"]==1
    assert json.loads((tmp_path / "output.progress.json").read_text())==final
    assert "completed" in run(EXE,"--progress",output,"--watch","--interval",1).stdout
    cfg["progress"]["enabled"]=False
    cfg["output"]["directory"]=str(tmp_path / "disabled")
    path.write_text(json.dumps(cfg))
    run(EXE,"--run-config",path,"--execute","--skip-calibration")
    assert not (tmp_path / "disabled.progress.json").exists()
    assert not (tmp_path / "disabled" / "_unidex_progress.json").exists()
