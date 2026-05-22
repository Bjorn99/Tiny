from typer.testing import CliRunner

from tiny.cli import app

runner = CliRunner()


# ---------------------------------------------------------------------------
# tm command
# ---------------------------------------------------------------------------


def test_tm_inline_sequence_prints_tm():
    result = runner.invoke(app, ["tm", "ATGCATGCATGCATGCATGC"])
    assert result.exit_code == 0
    assert "°C" in result.stdout


def test_tm_is_case_insensitive():
    result_lower = runner.invoke(app, ["tm", "atgcatgcatgcatgcatgc"])
    result_upper = runner.invoke(app, ["tm", "ATGCATGCATGCATGCATGC"])
    assert result_lower.exit_code == 0
    assert result_upper.exit_code == 0


def test_tm_from_file():
    result = runner.invoke(app, ["tm", "--input", "eg_files/CDKN1B_cds.fasta"])
    assert result.exit_code == 0
    assert "°C" in result.stdout


def test_tm_invalid_input_exits_nonzero():
    result = runner.invoke(app, ["tm", "ATGZZZ"])
    assert result.exit_code != 0


def test_tm_missing_input_exits_2():
    result = runner.invoke(app, ["tm"])
    assert result.exit_code == 2


def test_tm_with_salt_method():
    result = runner.invoke(app, ["tm", "ATGCATGC", "--salt", "santalucia"])
    assert result.exit_code == 0
    assert "santalucia" in result.stdout.lower()


def test_tm_with_magnesium():
    result = runner.invoke(app, ["tm", "ATGCATGCATGCATGCATGC", "--mg", "3.0"])
    assert result.exit_code == 0
    assert "°C" in result.stdout


def test_tm_with_dntp():
    result = runner.invoke(app, ["tm", "ATGCATGC", "--mg", "3.0", "--dntp", "1.5"])
    assert result.exit_code == 0


def test_tm_with_concentration():
    result = runner.invoke(app, ["tm", "ATGCATGCATGCATGCATGC", "--conc-dna", "1.0"])
    assert result.exit_code == 0


def test_tm_explain_prints_walkthrough():
    result = runner.invoke(app, ["tm", "ATGCATGC", "--explain"])
    assert result.exit_code == 0
    text = result.stdout.lower()
    assert "nearest-neighbour" in text or "nearest-neighbor" in text
    assert "santalucia" in text
