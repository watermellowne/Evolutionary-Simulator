import matplotlib
matplotlib.use("Agg")

from evosim.cli import main


def test_cli_prints_summary(capsys):
    main(["--N", "10", "--p0", "0.5", "--generations", "100",
          "--replicates", "5", "--seed", "42", "--no-plot"])
    out = capsys.readouterr().out
    assert "Replicate 1: lost at generation 39" in out
    assert "Summary: 1 fixed, 4 lost, 0 segregating" in out


def test_cli_saves_plot(tmp_path):
    out = tmp_path / "drift.png"
    main(["--N", "20", "--replicates", "3", "--seed", "1", "--out", str(out)])
    assert out.exists()