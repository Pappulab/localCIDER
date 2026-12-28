# localCIDER changelog
This file covers every version of localCIDER, with the newest first. Versions before 0.2.0 were pieced together from `docs/CHANGES.txt`, the update schedule in `docs/webpage.md` and the git history. Dates are when the version number was changed in the repository (or the date on the release tarball if that wasn't committed), so may be a few days off the PyPI release.

## Unreleased

* The version number now comes from the latest git tag, using versioningit, instead of being set in `src/localcider/backend/config.py`.
* The documentation now covers everything which was on the old GitHub Pages site and is still relevant.

## 0.2.0 (December 2026)

A clean-up release with no new features. kappa, Omega, delta, SCD, FCR, NCPR, hydropathy, PPII propensity, isoelectric point, molecular weight, WF complexity and LZW complexity are all unchanged.

### Fixes that change results or figures

* **Uversky plot**: the line between folded and unfolded proteins was drawn in the wrong place. It now follows the published boundary, `<R> = 2.785<H> - 1.151`. The points haven't moved, but proteins near the line can end up on the other side of it. For example, alpha-synuclein was just inside the unfolded region and is now just inside the folded region.
* **Linguistic complexity (LC)**: the last word in each window was skipped and the maximum number of words was too large, so values were too low and could never reach 1. LC values from earlier versions should be recalculated.
* **`write_compfile()`**: fractions were written with a % sign (e.g. 0.75% instead of 75.0%). These are now real percentages.
* **`misc/dasSCD.csv`**: the SCD values were made before the 2018 SCD fix (see 0.1.15), so they have been recalculated. The kappa values are unchanged.

### Sequence analysis

* `get_deltaMax(returnSeqDeltaMax=True)` returned `None` for the sequence if kappa had already been calculated.
* `set_phosphosites()` crashed for sites past the end of the sequence, and site 0 set the last residue. Both are now ignored.
* The number of phosphostates was wrong for sequences with 63 or more phosphosites.
* `get_linear_NCPR()` now raises an exception if the window is longer than the sequence, as `get_linear_FCR()` already did.
* Empty sequences and empty sequence files now raise a `SequenceException`.
* Sequence files can be lowercase and contain tabs, as sequences passed as strings already could.
* `set_HTMLColorResiduePalette()` now ignores the case of colour names, as documented.
* `plot_nardini_zscores()` could not be called from a `SequenceParameters` object.
* Local composition analysis no longer changes the list of groups it is given.
* `SequenceComplexityException` can now be imported from `localcider`, like the other exceptions.
* `localcider.localCIDER_version` was stuck at 0.1.18.

### Plotting

* `show_phaseDiagramPlot(getFig=True)` returned `None` instead of the figure.
* `show_multiple_phasePlot()` crashed for two or more sequences if no labels were given.
* `save_multiple_uverskyPlot2()` ignored `saveFormat` and always wrote a PNG.
* Plots along the sequence changed the font size of any plots made after them, including ones not made by localCIDER.
* Default line widths in composition plots could change between calls.
* Fixed the backend linear hydropathy plots, and the repeated missing font warnings.

### Wang-Landau and sequence permutation

* Wang-Landau sampling crashed with newer versions of numpy (1.25 and up) and Python (3.11 and up).
* The ZOOM algorithm could not be started using `run()`, and wrote its local histogram bins to the wrong file.
* The permutant generator crashed before finishing, did not return its sequences, and had the frequencies of its two moves the wrong way round.
* Block swap and charge cluster moves ignored frozen residues, and cluster moves could run forever. Block swaps also moved one residue too few.
* If residues are frozen, a normal Wang-Landau run now starts from the input sequence, so the frozen residues stay where they were.
* Keyfiles: the default algorithm was lost, numbers were read as text, and values had to be separated by exactly one space.
* Freeze files: blank lines caused a crash and positions were compared as text (so 9 was larger than 10).

### Packaging

* Packaging now uses `pyproject.toml`, which replaces `setup.py` and `setup.cfg`. Python 3.9 or newer is needed.
* The package is now in `src/localcider`. How localCIDER is imported and used hasn't changed.
* Tests are now in `tests/`, are run with `pytest`, and are no longer installed with the package.
* The version number is only set in `src/localcider/backend/config.py`.
* The script (and its output) used to find the most complex sequences is now in `scripts/`, as it was never used by the package itself.
* `README.txt` has been merged into `README.md`, and `webpage.MD` and `CHANGES.txt` are now in `docs/`.
* localCIDER is licensed under the GPL, version 3 or later. This is what the source files have always said, but `LICENSE.txt` contained version 2 and has been replaced.
* Copyright dates updated to 2014 - 2027.

### Documentation and tests

* New documentation in `docs/`, which is built with Sphinx and set up for Read the Docs. This includes a reference for every function, taken from the docstrings.
* Corrected function names, arguments and examples in `docs/webpage.md`, `README.md` and the docstrings. Note that `get_linear_*` functions return positions in the first row and values in the second, which was documented the wrong way round. Every parameter of every function is now described, and described using the right name.
* Added `tests/test_regressions.py`, which covers the fixes above. Also fixed a duplicated test name which meant `get_fraction_expanding()` was never tested, and complexity tests which could not fail if values were too low.

## 0.1.21 (May 2023)

* nardini is now an optional dependency, because it needs scipy < 1.6.3.

## 0.1.20 (May 2023)

* Added charge and residue patterning z-scores using nardini (Jared Lalmansingh).
* Fixed importing nardini after it was re-written.

## 0.1.19 (May 2021)

* Added the Wimley-White hydrophobicity scale (Matthew Murray).
* Added the reference sequences from Das & Pappu to `misc/`.

## 0.1.18 (December 2020)

* Fixed an error in `write_compfile()` introduced in 0.1.17.

## 0.1.17 (December 2020)

* Python 3 compatibility and regression fixes (John Bollinger).
* The composition file is now only written when `write_compfile()` is called.

## 0.1.16 (July 2020)

* Fixed packaging, so the backend data files are installed.
* Added the amino acid composition file, and changed "phase diagram" to "diagram of states" (Alex Keeley).

## 0.1.15 (July 2020)

* Removed Python 2 code and fixed the test suite.
* Fixed SCD, which left out nearest neighbour residues, and improved the Wang-Landau moves (Andrew Lyon, 2018).
* Fixed a typo which broke setting phosphosites (Vish Mullapudi, 2019).

## 0.1.14 (March to June 2017)

* Added sequence charge decoration (SCD).
* Cysteine and tyrosine are now titratable.
* Fixed molecular weight (water lost on forming peptide bonds) and the precision of the isoelectric point.
* Added a line thickness option for composition plots.

## 0.1.13 (March 2017)

* Added `get_molecular_weight()`.
* Fixed the isoelectric point for sequences with very low or high charge.

## 0.1.12 (February 2017)

* Added pH-dependent analysis.
* FASTA files can contain stop codons.

## 0.1.11 (December 2016)

* Added `get_linear_sigma()`.
* Updated the colours used for amino acid strings.
* scipy is only imported when it is needed.

## 0.1.10 (November 2016)

* Added sequence shuffling with frozen residues.
* Added the Kallenbach and Creamer PPII scales.
* Font sizes and line widths in figures now scale with the sequence.
* post2 fixed the text formatting in complexity figures.

## 0.1.9 (October 2016)

* Added local amino acid composition analysis and plots.
* Added kappa_X, a general patterning parameter for any two or three groups of residues.
* kappa-proline was redefined and renamed Omega (Martin *et al.*).
* post2 fixed a bug in the composition function, and post3 added scipy as a dependency.

## 0.1.8 (March 2016)

* Added WF, LC and LZW sequence complexity, and reduced alphabets.
* Added PPII propensity and kappa-proline.
* Linear NCPR, FCR, hydropathy and complexity can be returned as numpy arrays.
* Figures can be saved as PDFs, and bars are centred on their window.
* Added Python 3 support (Carlos Hernández).

## 0.1.5 to 0.1.7 (February to June 2015)

* NCPR and FCR plots now use bars instead of lines.
* Improved code readability.

## 0.1.4 (January 2015)

* Fixed Kyte-Doolittle hydropathy, where alanine was set to 0.

## 0.1.3 (October 2014)

* Fixed a bug from 0.1.2 for sequences with no neutral residues.
* Fixed the default plot titles and labels.
* Improved how sequences are assigned to diagram-of-states regions, and split regions 4 and 5.

## 0.1.2 (October 2014)

* Faster deltaMax, and fixes for sequences with extreme kappa values.
* More options for customizing plots, better documentation and more tests.

## 0.1.1 (August 2014)

* Better handling of whitespace in sequences, minor bug fixes and more tests.

## 0.1.0 (August 2014)

* Initial release.
