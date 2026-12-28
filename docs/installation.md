# Installation

localCIDER needs Python 3.9 or newer. We strongly recommend installing it in a `conda` environment (or a `virtualenv`), rather than using the version of Python which comes with your computer.

## Installing with pip

    pip install localcider

This also installs the packages localCIDER depends on (`numpy`, `scipy`, `matplotlib` and `biopython`) if you haven't already installed them.

If you encounter issues installing please [let us know](https://github.com/Pappulab/localCIDER/issues).

## Upgrading

localCIDER does not automatically update, but can be updated using

    pip install --upgrade localcider

See the [changelog](changelog.md) for what has changed in each version.

## Installing the development version

To install the current version of the code from GitHub use

    pip install git+https://github.com/Pappulab/localCIDER.git

If you want to edit the code yourself, download a copy and install it so that any changes you make are used straight away. The tests can then be run using `pytest`.

    git clone https://github.com/Pappulab/localCIDER.git
    cd localCIDER
    pip install -e ".[test]"
    pytest

## Nardini (optional)

The [Nardini](https://github.com/mshinn23/nardini) functions need the `nardini` package, which is not installed with localCIDER. This is because it needs an old version of `scipy` (before 1.7), so it's best installed in its own environment.

    pip install nardini

## Building this documentation

From a copy of the repository run

    pip install -e ".[docs]"
    sphinx-build docs docs/_build/html

and then open `docs/_build/html/index.html`.
