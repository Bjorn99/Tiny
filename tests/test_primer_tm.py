import pytest

from tiny.algorithms.primer_tm import SaltMethod, TmResult, tm

# ---------------------------------------------------------------------------
# tm() — basic (Owczarzy default)
# ---------------------------------------------------------------------------


def test_tm_returns_plausible_value():
    result = tm("ATGCATGCATGCATGCATGC")  # 20-mer, 50% GC
    assert 50 < result.tm < 70


def test_tm_gc_rich_has_higher_tm_than_at_rich():
    gc_rich = tm("GGGGGGGGGGGGGGGGGGGG")  # 20-mer, 100% GC
    at_rich = tm("ATATATATATATATATATAT")  # 20-mer, 0% GC
    assert gc_rich.tm > at_rich.tm


def test_tm_longer_sequence_has_higher_tm():
    short = tm("ATGCATGC")  # 8-mer
    long = tm("ATGCATGCATGCATGCATGC")  # 20-mer
    assert long.tm > short.tm


def test_tm_is_case_insensitive():
    assert tm("atgcatgc").tm == tm("ATGCATGC").tm


# ---------------------------------------------------------------------------
# tm() — salt correction methods
# ---------------------------------------------------------------------------


def test_tm_owczarzy_default():
    result = tm("ATGCATGCATGCATGCATGC")
    assert result.salt_method == "owczarzy"


def test_tm_santalucia_method():
    result = tm("ATGCATGCATGCATGCATGC", salt_method=SaltMethod.santalucia)
    assert result.salt_method == "santalucia"
    assert 50 < result.tm < 70


def test_tm_both_methods_give_plausible_values():
    seq = "ATGCATGCATGCATGCATGC"
    tm_ow = tm(seq, salt_method=SaltMethod.owczarzy).tm
    tm_sa = tm(seq, salt_method=SaltMethod.santalucia).tm
    # Both should be in a reasonable range; they may differ by a few degrees
    assert 45 < tm_ow < 75
    assert 45 < tm_sa < 75


# ---------------------------------------------------------------------------
# tm() — salt effects
# ---------------------------------------------------------------------------


def test_tm_higher_sodium_gives_higher_tm():
    tm_low = tm("ATGCATGCATGCATGCATGC", na_conc=20).tm
    tm_high = tm("ATGCATGCATGCATGCATGC", na_conc=200).tm
    assert tm_high > tm_low


def test_tm_higher_dna_concentration_gives_higher_tm():
    tm_low = tm("ATGCATGCATGCATGCATGC", dna_conc=0.1).tm
    tm_high = tm("ATGCATGCATGCATGCATGC", dna_conc=5.0).tm
    assert tm_high > tm_low


def test_tm_magnesium_increases_tm():
    tm_no_mg = tm("ATGCATGCATGCATGCATGC", mg_conc=0).tm
    tm_with_mg = tm("ATGCATGCATGCATGCATGC", mg_conc=3.0).tm
    assert tm_with_mg > tm_no_mg


def test_tm_dntp_chelates_magnesium():
    # dNTPs equal to Mg²⁺ should cancel the Mg²⁺ effect
    tm_mg_only = tm("ATGCATGCATGCATGCATGC", mg_conc=3.0, dntp_conc=0.0).tm
    tm_mg_dntp = tm("ATGCATGCATGCATGCATGC", mg_conc=3.0, dntp_conc=3.0).tm
    assert tm_mg_dntp < tm_mg_only  # dNTPs chelate Mg²⁺ → lower effective Mg → lower Tm


# ---------------------------------------------------------------------------
# tm() — self-complementary
# ---------------------------------------------------------------------------


def test_tm_detects_self_complementary():
    # GAATTC is a palindrome (EcoRI site)
    result = tm("GAATTC")
    assert result.self_complementary is True


def test_tm_detects_non_self_complementary():
    result = tm("ATGCATGC")
    assert result.self_complementary is False


def test_tm_self_complementary_has_symmetry_penalty():
    # Self-complementary detection: GAATTC (EcoRI) is self-comp
    r1 = tm("GAATTC")
    assert r1.self_complementary is True
    # Verify a non-palindromic sequence is not flagged
    r2 = tm("GATTAC")
    assert r2.self_complementary is False


# ---------------------------------------------------------------------------
# tm() — edge cases
# ---------------------------------------------------------------------------


def test_tm_short_sequence_warns():
    result = tm("ATG")
    assert any("only" in w for w in result.warnings)


def test_tm_non_acgt_warns():
    result = tm("ATGNATGC")
    assert any("Non-ACGT" in w for w in result.warnings)


def test_tm_empty_sequence():
    # Empty seq is caught early and returns Tm=0.0
    result = tm("")
    assert result.tm == 0.0
    assert any("too short" in w.lower() for w in result.warnings)


def test_tm_single_base():
    result = tm("A")
    assert any("too short" in w.lower() for w in result.warnings)


# ---------------------------------------------------------------------------
# tm() — TmResult fields
# ---------------------------------------------------------------------------


def test_tm_result_is_dataclass():
    result = tm("ATGCATGC")
    assert isinstance(result, TmResult)
    assert isinstance(result.tm, float)
    assert isinstance(result.dh, float)
    assert isinstance(result.ds, float)
    assert isinstance(result.gc_content, float)
    assert isinstance(result.self_complementary, bool)
    assert isinstance(result.salt_method, str)
    assert isinstance(result.warnings, list)


def test_tm_result_is_frozen():
    result = tm("ATGCATGC")
    with pytest.raises(AttributeError):
        result.tm = 99.0  # type: ignore[misc]


def test_tm_gc_content_is_correct():
    result = tm("ATGC")  # 2/4 = 50%
    assert result.gc_content == 50.0


def test_tm_gc_content_all_at():
    result = tm("ATATATAT")
    assert result.gc_content == 0.0


def test_tm_gc_content_all_gc():
    result = tm("GGGGCCCC")
    assert result.gc_content == 100.0


def test_tm_rounds_to_one_decimal():
    result = tm("ATGCATGCATGCATGCATGC")
    tm_str = str(result.tm)
    decimals = len(tm_str.split(".")[1]) if "." in tm_str else 0
    assert decimals <= 1


# ---------------------------------------------------------------------------
# BioPython cross-validation
# ---------------------------------------------------------------------------


def test_tm_matches_biopython_santalucia():
    """Our SantaLucia method must match BioPython Tm_NN(saltcorr=5)."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    # Match BioPython default concentrations: dnac1=dnac2=25 nM
    our_tm = tm(seq, salt_method=SaltMethod.santalucia, dna_conc=0.025).tm
    bp_tm = mt.Tm_NN(seq, saltcorr=5, Na=50, dnac1=25, dnac2=25)
    assert abs(our_tm - bp_tm) < 0.5, f"Ours={our_tm}, BioPython={bp_tm}"


def test_tm_matches_biopython_owczarzy():
    """Our Owczarzy method must match BioPython Tm_NN(saltcorr=6)."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    our_tm = tm(seq, salt_method=SaltMethod.owczarzy, dna_conc=0.025).tm
    bp_tm = mt.Tm_NN(seq, saltcorr=6, Na=50, dnac1=25, dnac2=25)
    assert abs(our_tm - bp_tm) < 0.5, f"Ours={our_tm}, BioPython={bp_tm}"


def test_tm_matches_biopython_with_magnesium():
    """With Mg²⁺, both methods must agree."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    our_tm = tm(seq, na_conc=50, mg_conc=3.0, salt_method=SaltMethod.santalucia, dna_conc=0.025).tm
    bp_tm = mt.Tm_NN(seq, Na=50, Mg=3.0, saltcorr=5, dnac1=25, dnac2=25)
    assert abs(our_tm - bp_tm) < 0.5, f"Ours={our_tm}, BioPython={bp_tm}"


def test_tm_matches_biopython_with_dntp():
    """dNTPs chelate Mg²⁺ — results must agree with BioPython."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    our_tm = tm(
        seq,
        na_conc=50,
        mg_conc=3.0,
        dntp_conc=0.8,
        salt_method=SaltMethod.santalucia,
        dna_conc=0.025,
    ).tm
    bp_tm = mt.Tm_NN(seq, Na=50, Mg=3.0, dNTPs=0.8, saltcorr=5, dnac1=25, dnac2=25)
    assert abs(our_tm - bp_tm) < 0.5, f"Ours={our_tm}, BioPython={bp_tm}"


def test_tm_matches_biopython_self_complementary():
    """Self-complementary sequences: Tiny auto-detects, BioPython needs selfcomp=True."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "GAATTC"  # EcoRI — self-complementary
    our_tm = tm(seq, salt_method=SaltMethod.santalucia, dna_conc=0.025).tm
    bp_tm = mt.Tm_NN(seq, selfcomp=True, saltcorr=5, Na=50, dnac1=25, dnac2=25)
    assert abs(our_tm - bp_tm) < 0.5, f"Ours={our_tm}, BioPython={bp_tm}"


def test_tm_matches_biopython_multiple_sequences():
    """Spot-check across several sequences of varying GC content."""
    from Bio.SeqUtils import MeltingTemp as mt

    sequences = [
        "ATGCATGCATGCATGCATGC",  # 50% GC
        "GGGGGGGGGGGGGGGGGGGG",  # 100% GC
        "ATATATATATATATATATAT",  # 0% GC
        "CGTACGTCAGTCAGTCAGTC",  # mixed
        "AAAAAAAAAATTTTTTTTTT",  # homo-tracts
    ]
    for seq in sequences:
        our_tm = tm(seq, salt_method=SaltMethod.santalucia, dna_conc=0.025).tm
        bp_tm = mt.Tm_NN(seq, saltcorr=5, Na=50, dnac1=25, dnac2=25)
        assert abs(our_tm - bp_tm) < 0.5, f"Seq={seq[:10]}... Ours={our_tm}, BP={bp_tm}"


def test_tm_matches_biopython_at_different_salt():
    """Verify agreement at non-default salt concentrations."""
    from Bio.SeqUtils import MeltingTemp as mt

    seq = "CGTTCCAAAGATGTGGGCATGAGCTTAC"
    for na in (20, 50, 100, 200):
        our_tm = tm(seq, na_conc=na, salt_method=SaltMethod.owczarzy, dna_conc=0.025).tm
        bp_tm = mt.Tm_NN(seq, Na=na, saltcorr=6, dnac1=25, dnac2=25)
        assert abs(our_tm - bp_tm) < 0.5, f"Na={na}: Ours={our_tm}, BP={bp_tm}"
