"""Condensed algorithm walk-throughs for --explain. The notebook carries the deep dive."""

TM_EXPLANATION = """\
Primer melting temperature in one paragraph
============================================
The nearest-neighbour (NN) thermodynamic model predicts the temperature at which
half of a DNA duplex has melted into single strands. Each adjacent dinucleotide
step (AA, AT, TA, ...) contributes an enthalpy (dH) and entropy (dS) term,
measured by SantaLucia (1998, PNAS 95:1460) at 1 M NaCl. The ten dinucleotide
pairs have been verified against BioPython, Primer3, and IDT OligoAnalyzer --
all four sources agree on the exact values.

The core formula is the two-state model:

  Tm = (dH * 1000) / (dS + 1.987 * ln(C/f))  -  273.15 degC

where C is the strand concentration (uM -> M) and f = 2 for non-self-
complementary duplexes or f = 1 for self-complementary ones.

Salt matters because cations screen the negative phosphate backbone, reducing
the entropic penalty of duplex formation. Tiny supports two salt-correction
methods:

  * owczarzy (default) -- Owczarzy et al. (2004), used by IDT OligoAnalyzer.
    A quadratic reciprocal correction fitted to 21 oligos across 69 mM-1.02 M
    Na+. Empirically the most accurate method (~1.6 degC average error).

  * santalucia -- SantaLucia (1998) entropy correction, used by BioPython
    (saltcorr=5). Adds 0.368 * (N-1) * ln[Na+] to dS before Tm calculation.
    Physically motivated but slightly less accurate at non-standard [Na+].

Mg2+ is converted to Na+-equivalent via von Ahsen et al. (2001):

  Na_eq = Na+ + 120 * sqrt(Mg2+ - dNTPs)   [all in mM]

dNTPs chelate Mg2+, so the effective Mg2+ is [Mg2+] - [dNTPs] (clamped at
zero). Self-complementary sequences (palindromes like GAATTC) are auto-detected
and receive a symmetry correction of -1.4 cal/mol*K.

The NN model assumes a two-state transition (duplex <-> random coil) with no
stable intermediates. This holds for short oligos (<60 nt) at low concentration
but breaks down for long sequences or those with stable secondary structure.
"""
