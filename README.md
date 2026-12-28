# localCIDER

[![PyPI version](https://img.shields.io/pypi/v/localcider)](https://pypi.org/project/localcider/)
[![Python version](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2FPappulab%2FlocalCIDER%2Fmaster%2Fpyproject.toml)](https://github.com/Pappulab/localCIDER/blob/master/pyproject.toml)
[![Documentation status](https://img.shields.io/readthedocs/localcider)](https://localcider.readthedocs.io/)
[![License](https://img.shields.io/github/license/Pappulab/localCIDER)](https://github.com/Pappulab/localCIDER/blob/master/LICENSE.txt)
[![PyPI downloads](https://img.shields.io/pypi/dm/localcider)](https://pypistats.org/packages/localcider)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.bpj.2016.11.3200-blue)](https://doi.org/10.1016/j.bpj.2016.11.3200)

**localCIDER** is a Python package developed by the lab of [Rohit Pappu at Washington University in St. Louis](http://pappulab.wustl.edu/) for calculating and plotting parameters associated with intrinsically disordered proteins (IDPs) and disordered regions (IDRs). **localCIDER** is the Python backend for [CIDER](https://pappulab.wustl.edu/CIDER/) (**C**lassification of **I**ntrinsically **D**isordered **E**nsemble **R**egions) - a webserver for the calculation of many of those same properties. Essentially, localCIDER lets you run CIDER's calculations locally, allowing you to create custom analysis pipelines which do not rely on the webserver.

This project was motivated by the need to rapidly and easily calculate the κ (kappa) parameter, as defined in the 2013 Das & Pappu PNAS paper [1], as well as provide a tool to easily plot a sequence on the diagram-of-states:

<img src="https://pappulab.wustl.edu/img/phase_diagram_small.png" width="400" alt="Diagram of states">

The original method for calculating κ involved an incredibly computationally expensive Monte Carlo step (used to determine the maximally segregated sequence), whereas localCIDER makes use of a newly developed algorithm that computes κ in O(1) time. More generally, localCIDER provides a wide range of sequence analysis routines for understanding, classifying, and designing disordered proteins.

## Documentation

**The full documentation is at [localcider.readthedocs.io](https://localcider.readthedocs.io/).** Good places to start are:

* [Getting started](https://localcider.readthedocs.io/en/latest/getting_started.html)
* [Sequence analysis](https://localcider.readthedocs.io/en/latest/sequence_analysis.html), which covers everything localCIDER can calculate
* [Plotting](https://localcider.readthedocs.io/en/latest/plotting.html)
* [Examples](https://localcider.readthedocs.io/en/latest/examples.html)
* [API reference](https://localcider.readthedocs.io/en/latest/api/sequenceParameters.html), with a full description of every function
* [Changelog](https://localcider.readthedocs.io/en/latest/changelog.html)

## Installation

To install run

    pip install localcider

We strongly recommend installing localCIDER in a `conda` environment (or a `virtualenv`). localCIDER needs Python 3.9 or newer, and `numpy`, `scipy`, `matplotlib` and `biopython` are installed with it.

## Usage

    from localcider.sequenceParameters import SequenceParameters

    # create a SequenceParameters object with your amino acid sequence
    SeqOb = SequenceParameters("DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVV")

    # calculate kappa, and save a diagram-of-states plot
    SeqOb.get_kappa()
    SeqOb.save_phaseDiagramPlot('my_snazzy_plot.png')

## Nardini

**NB: Nardini installation required**

To use nardini analysis described below, one must install nardini 'manually' - i.e. as of version 0.1.21 localCIDER does not enforce a hard dependency of nardini during installation. Nardini can be installed by running:

	pip install nardini 
	
### Nardini analysis

To perform Nardini-related analysis via a localCIDER SequenceParameter object, the following example is illustrative:

```
from localcider.sequenceParameters import SequenceParameters

# create a SequenceParameters object with your amino acid sequence
SeqObj = SequenceParameters('YOURSEQUENCEHERE')

# `num_scrambles` and `random_seed` are optional arguments. Shown
# below are their default values.
SeqObj.save_zscoresAndPlots(num_scrambles=100000, random_seed=None)
```

An interface for setting a random seed is provided for reproducibility. If no random seed is provided, one will be chosen and reported to the user. As analysis proceeds, the progress will be printed to the user in the command-line or Jupyter notebook. Upon completion, the generated plots (PNGs) as well as a zip file containing TSVs of the parameters as well as matrix representations of the plots will be exported.

The function `save_zscoresAndPlots` encapsulates several methods from the [Nardini package](https://github.com/mshinn23/nardini) into a user-friendly entry point for subsequent analysis. A complementary shell-interface (`nardini`) is also made available when the Nardini package is installed which can be paired with this method. To learn more, run `nardini -h` from the command-line or visit the Github repository for [Nardini](https://github.com/mshinn23/nardini#command-line-usage) for more details.

In addition to `save_zscoresAndPlots`, LocalCIDER also integrates a couple other [Nardini-based](https://github.com/mshinn23/nardini) methods. All three methods are detailed below:

| LocalCIDER Nardini Function | Parameters | Description |
|:--:|:--:|--|
| `save_zscoresAndPlots` | `num_scrambles=100000, random_seed=None` | Calculates the Nardini z-score of the input sequences and generates a ZIP file containing the Nardini analysis (TSV and CSV) as well as accompanying plots. |
| `calculate_zscore` | `num_scrambles=100000, random_seed=None` | This function performs the Nardini z-score analysis and returns a 5-item dictionary containing: 1) the original sequence; 2) the scrambled sequence; 3) the sequence number (used for book-keeping for many sequences); 4) the `reshaped_zvecdb` corresponding to the original sequence; and, 5) the `reshaped_zvecdbscr` corresponding to the scrambled sequences. |
| `plot_nardini_zscores` | `seq_name`, `zvec_db`, `typeall`, `index`, `savename`, `is_scrambled` | This function generates a ZIP file containing plots of the Nardini analysis. Parameters: `seq_name` (the name of the sequence); `zvec_db` (the numpy array corresponding to the zscore-vector used for calculations); `typeall` (the amino acid types used for the analysis contained within `zvec_db`); `index` (the index of `seq_name` in the `zvec_db`); `savename` (the base filename under which to save the plots); and, `is_scrambled` (a boolean that indicates whether or not the matrix corresponds to the scrambled sequence analysis). |

It should be noted that:

1. `save_zscoresAndPlots` is a convenience function which performs and exports the Nardini analysis in a single step. This method call produces a ZIP file that will contain the file `sequences.tsv` (the sequences analyzed). For every sequence contained within the input file, 4 additional files will also be generated and included in the ZIP file: `regular-<seq_name>.png` (the plot of the Nardini matrix of the original sequence); `scrambled-<seq_name>.png` (the plot of the Nardini matrix of the closest matching scrambled sequence); `zscore-original-sequence-<seq_name>.tsv` (the text file corresponding to the z-score matrix of the original sequence); and, `zscore-scrambled-sequence-<seq_name>.tsv` (the text file corresponding to the z-score matrix of the scrambled sequence). Contextually, this function encapsulates the functions of items 2 and 3 while also exporting them into a ZIP file.
2. `calculate_zscore` is meant for performing the Nardini analysis and using the output in another method. A Python dictionary is returned containing the relevant matrices and objects. No plots are generated.
3. `plot_nardini_zscores` is meant for plotting and saving images of the Nardini analysis (i.e. matrices) that were previously generated.

## Development

The package itself is in `src/localcider`, and the tests are in `tests`. To install localCIDER from a copy of this repository, so that changes to the code are used straight away, run

    pip install -e ".[test]"

Before committing changes please run the tests from the main directory using

    pytest

The version number comes from the latest git tag, using [versioningit](https://versioningit.readthedocs.io/), and isn't written in any file. To make a new release, commit everything and then run (using the new version number)

    git tag -a v0.2.1 -m "Version 0.2.1"
    git push --follow-tags
    python -m build

This makes the files to upload to PyPI in `dist`. Between releases the version also includes the number of commits since the last tag and the latest commit, e.g. `0.2.0.post1+g1234abc`. If you've installed localCIDER with `pip install -e`, run that again to update the version number.

The [documentation](https://localcider.readthedocs.io/) is in `docs`, and is built by Read the Docs. To build it yourself run

    pip install -e ".[docs]"
    sphinx-build docs docs/_build/html

## About

**localCIDER** was written by Alex Holehouse and James Ahad in the [Pappu Lab](http://pappulab.wustl.edu/). While Alex has since left the Pappu lab, he continues to maintain localCIDER - for now, please address all questions and bug reports [to him](http://www.holehouse.wustl.edu). Please cite localCIDER (and CIDER) as:

A.S. Holehouse, R.K. Das, J.N. Ahad, M.O.G. Richardson, R.V. Pappu (2017) CIDER: Resources to analyze sequence-ensemble relationships of intrinsically disordered proteins. Biophysical Journal, 112: 16-21

Also, make sure to cite the various studies used if you use analyses that make use of other datasets (e.g. PPII propensity, charge patterning, proline patterning, hydrophobicity etc.).

## License

localCIDER is free software, released under the GNU General Public License, version 3 or (at your option) any later version. See `LICENSE.txt` for the full text.

## References

[1] [Conformations of intrinsically disordered proteins are influenced by linear sequence distributions of oppositely charged residues](http://www.pnas.org/content/110/33/13392.short). R.K. Das & R.V. Pappu (2013) PNAS **110**, 33, pp13392–13397.
