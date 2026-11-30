import gzip
from pathlib import Path

import pytest
from click.testing import CliRunner

from tag_headers.cli import main
from tag_headers.core import tag_headers


def write(path: Path, records):
    with gzip.open(path, "wt") as f:
        for r in records:
            f.write("\n".join(r) + "\n")


def make(tmp_path, ids=("r1", "r2"), i2_ids=None, i1_seqs=None):
    i2_ids = i2_ids or ids
    i1_seqs = i1_seqs or ["AAAAAAAA"] * len(ids)
    paths = {k: tmp_path / f"{k}.fastq.gz" for k in ("i1", "i2", "r1", "r2")}
    write(
        paths["i1"],
        [
            (f"@{i} 1:N:0:AAAAAAAA", seq, "+", "IIIIIIII")
            for i, seq in zip(ids, i1_seqs)
        ],
    )
    write(
        paths["i2"],
        [(f"@{i} 2:N:0:AAAAAAAA", "CCCCCCCC", "+", "IIIIIIII") for i in i2_ids],
    )
    write(paths["r1"], [(f"@{i} 1:N:0:AAAAAAAA", "ACGT", "+", "IIII") for i in ids])
    write(paths["r2"], [(f"@{i} 2:N:0:AAAAAAAA", "TGCA", "+", "IIII") for i in ids])
    return paths


def test_tags_headers(tmp_path):
    p = make(tmp_path)
    calls = []
    n, dropped = tag_headers(
        p["i1"],
        p["i2"],
        p["r1"],
        p["r2"],
        tmp_path / "o1.fastq.gz",
        tmp_path / "o2.fastq.gz",
        on_batch=calls.append,
        batch_size=1,
    )
    assert n == 2 and dropped == 0 and calls == [1, 1]
    with gzip.open(tmp_path / "o1.fastq.gz", "rt") as f:
        lines = f.read().splitlines()
    assert lines[:4] == ["@r1 1:N:0:AAAAAAAA+CCCCCCCC", "ACGT", "+", "IIII"]
    with gzip.open(tmp_path / "o2.fastq.gz", "rt") as f:
        assert f.readline().strip() == "@r1 2:N:0:AAAAAAAA+CCCCCCCC"


def test_id_mismatch(tmp_path):
    p = make(tmp_path, i2_ids=("r1", "x"))
    with pytest.raises(ValueError, match="mismatch"):
        tag_headers(
            p["i1"], p["i2"], p["r1"], p["r2"], tmp_path / "o1.gz", tmp_path / "o2.gz"
        )


def test_count_mismatch(tmp_path):
    p = make(tmp_path)
    write(p["i2"], [("@r1 2:N:0:A", "CCCCCCCC", "+", "IIIIIIII")])
    with pytest.raises(ValueError, match="record counts"):
        tag_headers(
            p["i1"], p["i2"], p["r1"], p["r2"], tmp_path / "o1.gz", tmp_path / "o2.gz"
        )


def test_cli(tmp_path):
    p = make(tmp_path)
    out = tmp_path / "out"
    res = CliRunner().invoke(
        main, [f"--{k}={v}" for k, v in p.items()] + [f"--out-dir={out}"]
    )
    assert res.exit_code == 0, res.output
    assert (out / "r1.fastq.gz").exists()


def test_threads(tmp_path):
    p = make(tmp_path)
    out = tmp_path / "out"
    res = CliRunner().invoke(
        main, [f"--{k}={v}" for k, v in p.items()] + [f"--out-dir={out}", "--threads=4"]
    )
    assert res.exit_code == 0, res.output
    with gzip.open(out / "r1.fastq.gz", "rt") as f:
        assert f.readline().strip() == "@r1 1:N:0:AAAAAAAA+CCCCCCCC"


def test_strips_umi(tmp_path):
    rid = "LH1:543:FC:6:1101:6609:1069:rCTCACCTG"
    p = make(tmp_path, ids=(rid,))
    tag_headers(
        p["i1"], p["i2"], p["r1"], p["r2"], tmp_path / "o1.gz", tmp_path / "o2.gz"
    )
    for o, r in (("o1.gz", "1"), ("o2.gz", "2")):
        with gzip.open(tmp_path / o, "rt") as f:
            assert (
                f.readline().strip()
                == f"@LH1:543:FC:6:1101:6609:1069 {r}:N:0:AAAAAAAA+CCCCCCCC"
            )


def test_i7_filter(tmp_path):
    p = make(
        tmp_path, ids=("r1", "r2", "r3"), i1_seqs=("AAAAAAAA", "AAAAAAAT", "AAAAAAAA")
    )
    n, dropped = tag_headers(
        p["i1"],
        p["i2"],
        p["r1"],
        p["r2"],
        tmp_path / "o1.gz",
        tmp_path / "o2.gz",
        i7="AAAAAAAA",
    )
    assert (n, dropped) == (3, 1)
    for o in ("o1.gz", "o2.gz"):
        with gzip.open(tmp_path / o, "rt") as f:
            names = [line.split()[0] for line in f.read().splitlines()[::4]]
        assert names == ["@r1", "@r3"]


def test_cli_i7(tmp_path):
    p = make(tmp_path, i1_seqs=("AAAAAAAA", "CAAAAAAA"))
    out = tmp_path / "out"
    res = CliRunner().invoke(
        main,
        [f"--{k}={v}" for k, v in p.items()] + [f"--out-dir={out}", "--i7=aaaaaaaa"],
    )
    assert res.exit_code == 0, res.output
    assert "Dropped" in res.output and "Records written" in res.output
    with gzip.open(out / "r1.fastq.gz", "rt") as f:
        assert len(f.read().splitlines()) == 4
