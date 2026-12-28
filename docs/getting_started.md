# Getting started

Once localCIDER is [installed](installation.md) it can be used in a Python script, in a Jupyter notebook, or from an interactive Python prompt (where we recommend [IPython](https://ipython.org/)).

There are two main localCIDER modules:

* {py:mod}`localcider.sequenceParameters` lets you calculate many different parameters, as well as show or save plots relating to a specific sequence. ***This is the main module of interest.***
* {py:mod}`localcider.plots` lets you make plots from values you have already calculated, or which compare several sequences.

## Quick-start

The following code prints the kappa value of your sequence, and then plots your sequence on a diagram-of-states, saving it in the current directory as `my_snazzy_plot.png`.

```python
# import the relevant code
from localcider.sequenceParameters import SequenceParameters

# create a SequenceParameters object with your amino acid sequence
SeqOb = SequenceParameters("DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVV")

# carry out analysis
print(SeqOb.get_kappa())
SeqOb.save_phaseDiagramPlot('my_snazzy_plot.png')

# for publications we recommend using vector graphics and saving plots as PDF files
SeqOb.save_phaseDiagramPlot('my_snazzy_plot.pdf', saveFormat='pdf')
```

## Creating a SequenceParameters object

A {py:class}`~localcider.sequenceParameters.SequenceParameters` object can be created using a string with an amino acid sequence:

```python
from localcider.sequenceParameters import SequenceParameters

# the sequence below is the first 30 residues from alpha-synuclein
SeqOb = SequenceParameters("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAA")
```

or the name of a file, which is then read and parsed. This can be a FASTA file with a single sequence, or a text file which just contains a sequence:

```python
SeqOb = SequenceParameters(sequenceFile="syn.fasta")
```

Here the object is called `SeqOb`, but this could be named anything. We can then run a huge range of analysis routines on this object, e.g.

```python
SeqOb.get_FCR()
```

The functions available are described in [](sequence_analysis.md) and [](plotting.md).

## Interactive help

localCIDER contains an extensive set of help information. For any object or function simply use `help(<item>)` for a complete description, e.g.

```python
help(SeqOb)
help(SeqOb.get_kappa)
```

The same information can be found in the [API reference](api/sequenceParameters.rst).
