"""Primer melting temperature via nearest-neighbour thermodynamics.

SantaLucia 1998 unified parameters (DNA/DNA, 1 M NaCl). Two salt-correction
methods: Owczarzy 2004 (default, matches IDT OligoAnalyzer) and SantaLucia
1998 entropy correction (matches BioPython saltcorr=5).

Pure-Python leaf module; no pysam, no Rich, no BioPython.
"""

from dataclasses import dataclass, field
from enum import Enum
from math import log as _log
from math import sqrt as _sqrt


class SaltMethod(str, Enum):
    owczarzy = "owczarzy"
    santalucia = "santalucia"


# ---------------------------------------------------------------------------
# SantaLucia 1998 unified NN parameters (DNA/DNA, 1 M NaCl)
# Verified against: PNAS 95:1460 Table 2, BioPython DNA_NN3, Primer3 -tp 1.
# All four sources agree on every value.
# ---------------------------------------------------------------------------

# Canonical 10 unique NN pairs (SantaLucia 1998 Table 2). The remaining 6
# dinucleotides are derived via strand-inversion: XY/X'Y' and Y'X'/YX describe
# the same physical step, so the missing keys map to their reverse-complement
# counterparts.
_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2),  # AA/TT
    "AC": (-8.4, -22.4),  # AC/TG → reversed: GT/CA
    "AG": (-7.8, -21.0),  # AG/TC → reversed: CT/GA
    "AT": (-7.2, -20.4),  # AT/TA
    "CA": (-8.5, -22.7),  # CA/GT
    "CC": (-8.0, -19.9),  # CC/GG → reversed: GG/CC
    "CG": (-10.6, -27.2),  # CG/GC
    "CT": (-7.8, -21.0),  # CT/GA
    "GA": (-8.2, -22.2),  # GA/CT
    "GC": (-9.8, -24.4),  # GC/CG
    "GG": (-8.0, -19.9),  # GG/CC
    "GT": (-8.4, -22.4),  # GT/CA
    "TA": (-7.2, -21.3),  # TA/AT
    "TC": (-8.2, -22.2),  # TC/AG → reversed: GA/CT
    "TG": (-8.5, -22.7),  # TG/AC → reversed: CA/GT
    "TT": (-7.9, -22.2),  # TT/AA → reversed: AA/TT
}

# Terminal initiation — per terminus (SantaLucia 1998 / Allawi & SantaLucia 1997)
_TERM_GC = (0.1, -2.8)
_TERM_AT = (2.3, 4.1)

# Symmetry correction for self-complementary duplexes
_SYM_DS = -1.4  # cal/mol·K

R = 1.987  # cal/mol·K (gas constant)

_REVCOMP = str.maketrans("ACGTacgt", "TGCAtgca")


# ---------------------------------------------------------------------------
# Result dataclass
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TmResult:
    """Melting temperature calculation result."""

    tm: float  # °C
    dh: float  # kcal/mol
    ds: float  # cal/mol·K
    gc_content: float  # 0-100
    self_complementary: bool
    salt_method: str  # "owczarzy" | "santalucia"
    warnings: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# tm()
# ---------------------------------------------------------------------------


def tm(
    seq: str,
    dna_conc: float = 0.5,
    na_conc: float = 50.0,
    mg_conc: float = 0.0,
    dntp_conc: float = 0.0,
    salt_method: SaltMethod = SaltMethod.owczarzy,
) -> TmResult:
    """Melting temperature via nearest-neighbour thermodynamics.

    Args:
        seq: Primer sequence (5'→3'), case-insensitive, ACGT.
        dna_conc: Strand concentration in μM (default 0.5).
        na_conc: Monovalent cation (Na⁺) in mM (default 50).
        mg_conc: Mg²⁺ in mM (default 0). Converted to Na⁺-equivalent.
        dntp_conc: dNTP concentration in mM (default 0). Chelates Mg²⁺.
        salt_method: Salt correction method ("owczarzy" or "santalucia").

    Returns:
        TmResult with Tm in °C, ΔH°, ΔS°, GC content, and warnings.
    """
    s = seq.upper()
    warnings: list[str] = []

    # --- validate ---
    if len(s) < 2:
        return TmResult(
            tm=0.0,
            dh=0.0,
            ds=0.0,
            gc_content=0.0,
            self_complementary=False,
            salt_method=salt_method.value,
            warnings=[*warnings, f"Sequence too short ({len(s)} nt); cannot compute Tm."],
        )

    if len(s) < 4:
        warnings.append(f"Sequence is only {len(s)} nt; NN model is unreliable below ~8 nt.")

    non_acgt = set(s) - {"A", "C", "G", "T"}
    if non_acgt:
        warnings.append(
            f"Non-ACGT bases present: {''.join(sorted(non_acgt))}. "
            f"NN parameters are undefined for ambiguous bases."
        )

    # --- sum nearest-neighbour contributions ---
    dh: float = 0.0
    ds: float = 0.0
    for i in range(len(s) - 1):
        dh_nn, ds_nn = _NN.get(s[i : i + 2], (0.0, 0.0))
        dh += dh_nn
        ds += ds_nn

    # --- terminal initiation (both ends independently) ---
    for base in (s[0], s[-1]):
        if base in ("G", "C"):
            dh += _TERM_GC[0]
            ds += _TERM_GC[1]
        else:
            dh += _TERM_AT[0]
            ds += _TERM_AT[1]

    # --- symmetry correction ---
    self_comp = s == s.translate(_REVCOMP)[::-1]
    if self_comp:
        ds += _SYM_DS

    # --- effective monovalent cation (von Ahsen et al. 2001) ---
    eff_mg = max(0.0, mg_conc - dntp_conc)
    na_eq_mM = na_conc
    if eff_mg > 0:
        na_eq_mM += 120.0 * _sqrt(eff_mg)
    na_eq_mM = max(na_eq_mM, 0.001)  # floor to avoid ln(0)
    na_eq_M = na_eq_mM / 1000.0

    # --- Tm at 1 M Na⁺ (Kelvin) ---
    c_M = dna_conc * 1e-6  # μM strand → M (individual strand concentration)
    # SantaLucia convention: CT = total strand concentration = 2 * c_M for
    # non-self-comp duplexes (equal strands). CT/4 = c_M/2. For self-comp
    # duplexes, CT = c_M (one strand type, both halves of the same molecule).
    f = 1.0 if self_comp else 2.0
    dh_cal = dh * 1000.0  # kcal → cal

    denom = ds + R * _log(c_M / f)
    # Both ΔS and R·ln(C/f) are negative for duplex formation, so denom is
    # always negative under realistic conditions. Only guard against division
    # by zero (theoretically impossible for WC pairs at μM concentrations).
    if denom == 0:
        return TmResult(
            tm=0.0,
            dh=round(dh, 2),
            ds=round(ds, 2),
            gc_content=round(_gc_frac(s) * 100, 1),
            self_complementary=self_comp,
            salt_method=salt_method.value,
            warnings=[*warnings, "Division by zero in Tm calculation."],
        )

    tm_k_1M = dh_cal / denom

    # --- salt correction ---
    if salt_method == SaltMethod.santalucia:
        # SantaLucia 1998 entropy correction (BioPython saltcorr=5)
        n_steps = len(s) - 1
        ds_corrected = ds + 0.368 * n_steps * _log(na_eq_M)
        tm_k = dh_cal / (ds_corrected + R * _log(c_M / f))
    else:
        # Owczarzy 2004 reciprocal correction (BioPython saltcorr=6, IDT default)
        f_gc = _gc_frac(s)
        ln_na = _log(na_eq_M)
        corr = (4.29 * f_gc - 3.95) * 1e-5 * ln_na + 9.40e-6 * ln_na * ln_na
        tm_k = 1.0 / (1.0 / tm_k_1M + corr)

    tm_c = tm_k - 273.15

    if tm_c < 0:
        warnings.append(f"Calculated Tm is {tm_c:.1f} °C; verify salt and concentration values.")

    return TmResult(
        tm=round(tm_c, 1),
        dh=round(dh, 2),
        ds=round(ds, 2),
        gc_content=round(_gc_frac(s) * 100, 1),
        self_complementary=self_comp,
        salt_method=salt_method.value,
        warnings=warnings,
    )


def _gc_frac(seq: str) -> float:
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)
