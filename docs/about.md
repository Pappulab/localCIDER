# About

localCIDER was developed in the [Pappu lab](http://pappulab.wustl.edu/) by Alex Holehouse, with additional code by James Ahad and Mary Richardson. Many of the early ideas were pioneered by Dr. Rahul Das. While Alex has since left the Pappu lab, he [continues to maintain localCIDER](http://www.holehouse.wustl.edu).

We believe scientific software should be held to the same (or higher) standards as general commercial and open source projects. To this end we use Git for version control, employ standard conventions for versioning, run an ever-expanding set of unit tests, and try to ensure all code is well structured and well documented. The source code is fully open and [can be viewed here](https://github.com/Pappulab/localCIDER).

## Citing localCIDER

Please cite localCIDER (and CIDER) as:

A.S. Holehouse, R.K. Das, J.N. Ahad, M.O.G. Richardson, R.V. Pappu (2017) CIDER: Resources to analyze sequence-ensemble relationships of intrinsically disordered proteins. Biophysical Journal, 112: 16-21

Also, make sure to cite the various studies used if you use analyses that make use of other datasets (e.g. PPII propensity, charge patterning, proline patterning, hydrophobicity etc.). These are listed in the [references](references.md).

## Bugs and feature requests

Please report any bugs [on GitHub](https://github.com/Pappulab/localCIDER/issues).

We'd like localCIDER to be the single-software solution for sequence analysis. To this end, if you have analysis routines you would like to be incorporated please contact us about adding these into localCIDER. If you can provide us with Python code for performing the analysis this makes it much easier for us to add.

## License

localCIDER is free software, released under the GNU General Public License, version 3 or (at your option) any later version.

## Thanks

Many people have been involved in this project. We'll try and include an up-to-date list here:

* Paul Nobrega (University of Massachusetts) for bug reports and the Windows installation instructions
* Davide Mercadante (Heidelberger Institut fur Theoretische Studien) for bug reports and code development to improve plotting customization
* Katra Kolsek (Heidelberger Institut fur Theoretische Studien) for bug reports and code development to improve plotting customization
* Alex Chin (Johns Hopkins University) for a crucial bug report
* Thomas Pranzatelli (Washington University in St. Louis) for testing and bug reports
* Carlos Hernández (Stanford University) for Python 3 support and PEP8 compliance
* Luke Wheeler (University of Oregon) for Python 3 testing
* Xiaohan Li (Yale University) for corrections to text
* Sean Cascarina (Colorado State University) for finding a bug where stop-codons are not dealt with correctly in FASTA files
* David Sanders and Anastasia Repouliou (Princeton University) for the suggestion of introducing pH dependent charge analysis and bug reports
* Alex Keely for various updates
* John Bollinger for major updates to Python3 compatibility, bug fixes, error correction.
* Matthew Murray for adding the Wimley-White hydrophobicity table
