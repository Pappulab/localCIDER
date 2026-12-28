# Sequence analysis

All of the functions on this page are called using a {py:class}`~localcider.sequenceParameters.SequenceParameters` object, e.g. `SeqOb.get_FCR()`. Click on a function for a full description. Numbers in square brackets refer to the [references](references.md).

## Whole sequence properties

These functions return a single value for the whole sequence.

### Charge

Function | Description
:--- | :---
{py:meth}`.get_FCR` | Fraction of charged residues
{py:meth}`.get_NCPR` | Net charge per residue [5]
{py:meth}`.get_mean_net_charge` | Absolute value of the net charge per residue
{py:meth}`.get_fraction_positive` | Fraction of residues which are positively charged (R/K)
{py:meth}`.get_fraction_negative` | Fraction of residues which are negatively charged (D/E)
{py:meth}`.get_countPos` | Number of positively charged residues
{py:meth}`.get_countNeg` | Number of negatively charged residues
{py:meth}`.get_countNeut` | Number of neutral residues
{py:meth}`.get_isoelectric_point` | Isoelectric point (pI)
{py:meth}`.get_phasePlotRegion` | Region of the diagram-of-states where the sequence falls [2]

#### Changing the pH

`get_FCR()`, `get_NCPR()`, `get_mean_net_charge()` and `get_fraction_expanding()` can be given a pH, e.g. `SeqOb.get_NCPR(pH=5.5)`. If no pH is given we assume a neutral pH where only R/K/D/E are charged. If a pH is given then R/K/D/E/C/Y/H are all considered titratable residues, using the pKa values below.

Residue | C | Y | H | E | D | K | R
:--- | :---: | :---: | :---: | :---: | :---: | :---: | :---:
pKa | 8.5 | 10.1 | 6.5 | 4.1 | 3.9 | 10.0 | 12.5

### Charge and residue patterning

Function | Description
:--- | :---
{py:meth}`.get_kappa` | Kappa, which describes how well mixed positively and negatively charged residues are [2]. This is delta / delta-max.
{py:meth}`.get_delta` | Delta, as defined when calculating kappa [2]
{py:meth}`.get_deltaMax` | Largest possible delta for a sequence of this composition
{py:meth}`.get_SCD` | Sequence charge decoration [15]
{py:meth}`.get_Omega` | Omega, which describes the patterning between charged/proline residues and all other residues [14]
{py:meth}`.get_Omega_sequence` | The sequence used to calculate Omega, where R/K/D/E/P residues are 'X' and all other residues are 'O'. This gives a clear visual description of the charge/proline patterning.
{py:meth}`.get_kappa_X` | Patterning of any two or three groups of residues

### Hydropathy, composition and conformation

Function | Description
:--- | :---
{py:meth}`.get_length` | Sequence length
{py:meth}`.get_molecular_weight` | Molecular weight
{py:meth}`.get_amino_acid_fractions` | Dictionary with the fraction of each amino acid
{py:meth}`.write_compfile` | Writes a file with the percentage of each amino acid
{py:meth}`.get_mean_hydropathy` | Mean hydropathy using a Kyte-Doolittle scale shifted to go from 0 to 9 (instead of -4.5 to 4.5) [3]
{py:meth}`.get_uversky_hydropathy` | Mean hydropathy using a Kyte-Doolittle scale normalized to go from 0 to 1 [3,4]
{py:meth}`.get_WW_hydropathy` | Mean hydropathy using the Wimley-White scale [16]
{py:meth}`.get_fraction_disorder_promoting` | Fraction of residues which are 'disorder promoting' [1]. Note this is NOT a disorder prediction!
{py:meth}`.get_fraction_expanding` | Fraction of residues which are predicted to contribute to chain expansion (E/D/R/K/P)
{py:meth}`.get_PPII_propensity` | Mean polyproline II propensity. By default this uses the scale by Elam et al. [6], but `mode='creamer'` and `mode='kallenbach'` use scales by Rucker et al. and Shi et al. respectively [12,13].

## Properties along the sequence

These functions calculate a property in a sliding window along the sequence. They return a 2D `numpy` array, where the first row contains positions along the sequence and the second row contains the values.

Function | Description
:--- | :---
{py:meth}`.get_linear_FCR` | Fraction of charged residues
{py:meth}`.get_linear_NCPR` | Net charge per residue
{py:meth}`.get_linear_sigma` | Sigma, which is NCPR<sup>2</sup> / FCR. This describes the local charge asymmetry, and is used to calculate kappa.
{py:meth}`.get_linear_hydropathy` | Kyte-Doolittle hydropathy, normalized to go from 0 to 1 [3]
{py:meth}`.get_linear_complexity` | Sequence complexity (see below)

The size of the window is set using `blobLen`. Other than for sequence complexity, windows always move along the sequence one residue at a time.

```python
positions, values = SeqOb.get_linear_NCPR(blobLen=5)
```

### Local composition

{py:meth}`.get_linear_sequence_composition` returns positions along the sequence, and a matrix with the density of one or more groups of amino acids at each position (one row per group). The groups are set using `grps`, which is a list of lists of amino acids. If no groups are provided then amino acids are grouped by their physicochemical properties, which is the same as using

```python
grps = [['E','D'],                      # acidic
        ['R','K'],                      # basic
        ['R','K','E','D'],              # charged
        ['Q','N','S','T','G','H','C'],  # polar
        ['A','L','M','I','V'],          # aliphatic
        ['F','Y','W'],                  # aromatic
        ['P']]                          # proline
```

### Sequence complexity

{py:meth}`.get_linear_complexity` provides three different measures of sequence complexity, which are chosen using `complexityType`:

`WF`
: Wootton-Federhen complexity [8], which reports on the sequence's local Shannon entropy, and is the complexity measure used in the SEG algorithm. This is the default.

`LC`
: Linguistic complexity [9], which is the number of distinct subsequences ('words') over the maximum number of different subsequences given the alphabet size and the word size. The word size is set using `wordSize` (3 by default).

`LZW`
: Lempel-Ziv-Welch complexity [10], which effectively asks how efficiently the sequence can undergo lossless compression using unique subsequences.

The window size is set using `blobLen` (10 by default) and the number of residues it moves by is set using `stepSize` (1 by default). We recommend further reading of the associated literature to better understand these complexity measures.

### Reduced alphabets

Complexity can also be calculated using a reduced alphabet, where similar amino acids are treated as the same residue. {py:meth}`.get_reduced_alphabet_sequence` returns the sequence itself in a reduced alphabet.

Both functions use `alphabetSize` to choose one of the alphabets below. All of these except eleven are based on alphabets defined in [11].

```text
two      - [(LVIMCAGSTPFYW), (EDNQKRH)]
three    - [(LVIMCAGSTP), (FYW), (EDNQKRH)]
four     - [(LVIMC), (AGSTP), (FYW), (EDNQKRH)]
five     - [(LVIMC), (ASGTP), (FYW), (EDNQ), (KRH)]
six      - [(LVIM), (ASGT), (PHC), (FYW), (EDNQ), (KR)]
eight    - [(LVIMC), (AG), (ST), (P), (FYW), (EDNQ), (KR), (H)]
ten      - [(LVIM), (C), (A), (G), (ST), (P), (FYW), (EDNQ), (KR), (H)]
eleven   - [(LVIM), (C), (A), (G), (ST), (P), (FYW), (ED), (NQ), (KR), (H)]
twelve   - [(LVIM), (C), (A), (G), (ST), (P), (FY), (W), (EQ), (DN), (KR), (H)]
fifteen  - [(LVIM), (C), (A), (G), (S), (T), (P), (FY), (W), (E), (Q), (D), (N), (KR), (H)]
eighteen - [(LM), (VI), (C), (A), (G), (S), (T), (P), (F), (Y), (W), (E), (D), (N), (Q), (K), (R), (H)]
twenty   - all twenty!
```

You can also define your own alphabet using `userAlphabet`, which is a dictionary where each of the 20 amino acids is mapped to another amino acid. This is somewhat tedious, but it helps avoid errors where specific amino acids are missed.

## Phosphorylation

These functions consider the impact of phosphorylation on the electrostatic properties of your sequence. Note this makes the highly simplifying assumption that phosphorylation of a Ser/Thr/Tyr residue simply adds a single negative charge to your protein. In reality, many other properties of the chain are impacted by phosphorylation.

Function | Description
:--- | :---
{py:meth}`.get_all_phosphorylatable_sites` | Positions of all Ser/Thr/Tyr residues. Note this DOES NOT make any inference about accessibility or binding/recognition motifs.
{py:meth}`.set_phosphosites` | Sets the positions which can be phosphorylated. This can be called multiple times, and positions which aren't S/T/Y are ignored.
{py:meth}`.get_phosphosites` | Positions set using `set_phosphosites()`
{py:meth}`.clear_phosphosites` | Clears any positions which have been set
{py:meth}`.get_kappa_after_phosphorylation` | Kappa assuming every site which has been set is phosphorylated
{py:meth}`.get_phosphosequence` | The fully phosphorylated sequence, where phosphorylated residues are replaced with glutamate (E)
{py:meth}`.get_full_phosphostatus_kappa_distribution` | Kappa and other parameters for every possible combination of phosphorylated sites

Note that positions are numbered from 1.

```{warning}
The number of combinations used by `get_full_phosphostatus_kappa_distribution()` is 2<sup>n</sup> for n phosphosites, so this gets very slow as the number of sites increases.
```

## Shuffling sequences

{py:meth}`.get_shuffled_sequence` returns a new `SequenceParameters` object with a shuffled version of the sequence, and leaves the original object as it was. Residues whose positions are in `frozen` are not moved. Unlike phosphosites, these positions are numbered from 0.

```python
# shuffle everything except for the first three residues
shuffled = SeqOb.get_shuffled_sequence(frozen={0, 1, 2})
print(shuffled.get_sequence())
```

## Coloured sequences

{py:meth}`.get_HTMLColorString` returns an HTML string with your sequence, where residues are coloured by type. The colours can be changed using {py:meth}`.set_HTMLColorResiduePalette`, which needs a dictionary that maps each of the 20 amino acids to one of the following colours: aqua, black, blue, fuchsia, gray, green, lime, maroon, navy, olive, orange, purple, red, silver, teal, white, and yellow.

## Nardini

Nardini calculates z-scores which describe how different groups of residues are patterned with respect to one another, by comparing your sequence with a large number of scrambled sequences. This needs the `nardini` package (see [](installation.md)).

Function | Description
:--- | :---
{py:meth}`.save_zscoresAndPlots` | Carries out the analysis and saves the results and plots as a ZIP file
{py:meth}`.calculate_zscore` | Carries out the analysis and returns the results as a dictionary
{py:meth}`.plot_nardini_zscores` | Plots results which have already been calculated

```python
# num_scrambles and random_seed are optional. If no random seed is provided
# one will be chosen and printed, so results can be reproduced
SeqOb.save_zscoresAndPlots(num_scrambles=100000, random_seed=None)
```

The ZIP file contains the sequences analyzed (`sequences.tsv`) and four files for each sequence:

* `regular-<seq_name>.png` and `scrambled-<seq_name>.png`, which are plots of the z-score matrix for the original sequence and the closest matching scrambled sequence
* `zscore-original-sequence-<seq_name>.tsv` and `zscore-scrambled-sequence-<seq_name>.tsv`, which are the same matrices as text files
