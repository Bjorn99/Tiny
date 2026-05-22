# Scientific References

## Core Algorithms and Methods

### Sequence Alignment
1. Needleman, S.B. and Wunsch, C.D. (1970). "A general method applicable to the search for similarities in the amino acid sequence of two proteins." Journal of Molecular Biology, 48(3), 443-453.
   - Original paper describing the Needleman-Wunsch algorithm for global sequence alignment

2. Smith, T.F. and Waterman, M.S. (1981). "Identification of common molecular subsequences." Journal of Molecular Biology, 147(1), 195-197.
   - Original paper describing the Smith-Waterman algorithm for local sequence alignment

### Motif Finding
3. Bailey, T.L. and Elkan, C. (1994). "Fitting a mixture model by expectation maximization to discover motifs in biopolymers." Proceedings of the Second International Conference on Intelligent Systems for Molecular Biology, 28-36.
   - Reference for probabilistic motif discovery methods

4. Lawrence, C.E. et al. (1993). "Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment." Science, 262(5131), 208-214.
   - Foundational paper on statistical approaches to motif finding

### Regulatory Elements
5. Bucher, P. (1990). "Weight matrix descriptions of four eukaryotic RNA polymerase II promoter elements derived from 502 unrelated promoter sequences." Journal of Molecular Biology, 212(4), 563-578.
   - Reference for promoter element consensus sequences

6. Mathelier, A. et al. (2016). "JASPAR 2016: a major expansion and update of the open-access database of transcription factor binding profiles." Nucleic Acids Research, 44(D1), D110-D115.
   - Source for regulatory element patterns and matrices

### DNA Sequence Analysis
7. Cornish-Bowden, A. (1985). "Nomenclature for incompletely specified bases in nucleic acid sequences: recommendations 1984." Nucleic Acids Research, 13(9), 3021-3030.
   - IUPAC ambiguous base notation standard

8. Rice, P., Longden, I., and Bleasby, A. (2000). "EMBOSS: The European Molecular Biology Open Software Suite." Trends in Genetics, 16(6), 276-277.
   - Reference for standard bioinformatics algorithms

## Tools and Libraries

### BioPython
9. Cock, P.J.A. et al. (2009). "Biopython: freely available Python tools for computational molecular biology and bioinformatics." Bioinformatics, 25(11), 1422-1423.
   - Main BioPython library reference

### File Formats
10. Pearson, W.R. and Lipman, D.J. (1988). "Improved tools for biological sequence comparison." Proceedings of the National Academy of Sciences, 85(8), 2444-2448.
   - FASTA format reference

11. Cock, P.J.A. et al. (2010). "The Sanger FASTQ file format for sequences with quality scores, and the Solexa/Illumina FASTQ variants." Nucleic Acids Research, 38(6), 1767-1771.
   - FASTQ format specifications

12. Benson, D.A. et al. (2013). "GenBank." Nucleic Acids Research, 41(Database issue), D36-D42.
   - GenBank format reference

## Molecular Biology Concepts

### DNA Structure and Properties
13. Watson, J.D. and Crick, F.H.C. (1953). "Molecular Structure of Nucleic Acids: A Structure for Deoxyribose Nucleic Acid." Nature, 171(4356), 737-738.
   - Foundational paper on DNA structure

14. Chargaff, E. (1950). "Chemical specificity of nucleic acids and mechanism of their enzymatic degradation." Experientia, 6(6), 201-209.
   - Base composition rules

### Regulatory Elements and Gene Expression
15. Goldberg, M.L. (1979). "Sequence Analysis of Drosophila Histone Genes." Stanford University Ph.D. Dissertation.
   - Early TATA box characterization

16. Grosschedl, R. and Birnstiel, M.L. (1980). "Identification of regulatory sequences in the prelude sequences of an H2A histone gene by the study of specific deletion mutants in vivo." Proceedings of the National Academy of Sciences, 77(3), 1432-1436.
   - CAAT box identification and characterization

## Genetic Code and Translation

19. NCBI Genetic Codes. National Center for Biotechnology Information. https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
   - Definitive reference for NCBI translation tables 1-33. Tiny ships tables 1, 2, 3, 4, 5, 6, and 11.

20. Elzanowski, A., & Ostell, J. (2019). The Genetic Codes. In *The NCBI Handbook*. National Center for Biotechnology Information.
   - Detailed annotation of genetic code variations across organisms and organelles.

## DNA Thermodynamics and Primer Design

21. SantaLucia, J., Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proceedings of the National Academy of Sciences*, *95*(4), 1460-1465. https://doi.org/10.1073/pnas.95.4.1460
   - Canonical unified nearest-neighbour parameters (deltaH, deltaS) for all 10 unique Watson-Crick dinucleotide pairs. Terminal initiation parameters and symmetry correction. Eqs. 7-8 define the salt-dependent entropy correction.

22. Allawi, H. T., & SantaLucia, J., Jr. (1997). Thermodynamics and NMR of internal G-T mismatches in DNA. *Biochemistry*, *36*(34), 10581-10594. https://doi.org/10.1021/bi962590c
   - Baseline Watson-Crick NN parameters used in BioPython's DNA_NN3 table.

23. SantaLucia, J., Jr., & Hicks, D. (2004). The thermodynamics of DNA structural motifs. *Annual Review of Biophysics and Biomolecular Structure*, *33*, 415-440. https://doi.org/10.1146/annurev.biophys.32.110601.141800
   - Comprehensive review confirming the 1998 WC parameters and extending thermodynamics to mismatches, bulges, and hairpins.

24. Owczarzy, R., You, Y., Moreira, B. G., Manthey, J. A., Huang, L., Behlke, M. A., & Walder, J. A. (2004). Effects of sodium ions on DNA duplex oligomers: Improved predictions of melting temperatures. *Biochemistry*, *43*(12), 3537-3554. https://doi.org/10.1021/bi034621r
   - Quadratic salt correction formula (method 6 in BioPython). Default salt correction in Tiny's `tm` command.

25. Owczarzy, R., Moreira, B. G., You, Y., Behlke, M. A., & Walder, J. A. (2008). Predicting stability of DNA duplexes in solutions containing magnesium and monovalent cations. *Biochemistry*, *47*(19), 5336-5353. https://doi.org/10.1021/bi702363u
   - Divalent cation (Mg2+) correction. Used by IDT OligoAnalyzer.

26. von Ahsen, N., Wittwer, C. T., & Schutz, E. (2001). Oligonucleotide melting temperatures under PCR conditions: Nearest-neighbor corrections for Mg2+, deoxynucleotide triphosphate, and dimethyl sulfoxide concentrations with comparison to alternative empirical formulas. *Clinical Chemistry*, *47*(11), 1956-1961. https://doi.org/10.1093/clinchem/47.11.1956
   - Na+ equivalent formula: Na_eq = Na+ + 120 * sqrt(Mg2+ - dNTPs). Universally adopted by BioPython, Primer3, and IDT.

27. Rychlik, W., Spencer, W. J., & Rhoads, R. E. (1990). Optimization of the annealing temperature for DNA amplification in vitro. *Nucleic Acids Research*, *18*(21), 6409-6412.
   - Tm formula used by Primer3. Superseded by SantaLucia (1998) for salt correction but historically important.

28. Bommarito, S., Peyret, N., & SantaLucia, J., Jr. (2000). Thermodynamic parameters for DNA sequences with dangling ends. *Nucleic Acids Research*, *28*(9), 1929-1934.
   - Dangling-end parameters used by BioPython and IDT for partial-overlap calculations.

## Review Articles
29. Durbin, R., Eddy, S.R., Krogh, A., and Mitchison, G. (1998). "Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids." Cambridge University Press.
   - Comprehensive review of sequence analysis methods

30. D'haeseleer, P. (2006). "What are DNA sequence motifs?" Nature Biotechnology, 24(4), 423-425.
   - Review of motif finding concepts and approaches

## Additional Resources
31. Mount, D.W. (2004). "Bioinformatics: Sequence and Genome Analysis." Cold Spring Harbor Laboratory Press.
   - Comprehensive textbook on sequence analysis

32. Gusfield, D. (1997). "Algorithms on Strings, Trees, and Sequences: Computer Science and Computational Biology." Cambridge University Press.
   - Algorithmic foundations of sequence analysis

Note: These references represent the foundational work upon which this tool is built. For the most current research and methods in bioinformatics, users are encouraged to consult recent literature and reviews in their specific area of interest.
