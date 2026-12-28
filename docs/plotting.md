# Plotting

Plots can be made in two ways:

* Using a `SequenceParameters` object, for plots of a single sequence.
* Using the {py:mod}`localcider.plots` module, for plots of values you've already calculated, or plots which compare several sequences.

In both cases there are two types of function. Functions which start with `show_` display a plot on the screen, while functions which start with `save_` save it to a file.

## Plotting a single sequence

These functions are called using a {py:class}`~localcider.sequenceParameters.SequenceParameters` object. The examples on this page all use alpha-synuclein:

```{eval-rst}
.. plot::
   :context: reset
   :filename-prefix: setup
   :nofigs:

   from localcider.sequenceParameters import SequenceParameters

   SeqOb = SequenceParameters(
       "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVH"
       "GVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQL"
       "GKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA")
```

Plot | Show on screen | Save to file
:--- | :--- | :---
Diagram-of-states [2] | {py:meth}`.show_phaseDiagramPlot` | {py:meth}`.save_phaseDiagramPlot`
Uversky plot [4] | {py:meth}`.show_uverskyPlot` | {py:meth}`.save_uverskyPlot`
Fraction of charged residues | {py:meth}`.show_linearFCR` | {py:meth}`.save_linearFCR`
Net charge per residue | {py:meth}`.show_linearNCPR` | {py:meth}`.save_linearNCPR`
Sigma | {py:meth}`.show_linearSigma` | {py:meth}`.save_linearSigma`
Hydropathy | {py:meth}`.show_linearHydropathy` | {py:meth}`.save_linearHydropathy`
Sequence complexity | {py:meth}`.show_linearComplexity` | {py:meth}`.save_linearComplexity`
Local composition | | {py:meth}`.save_linearComposition`

### Diagram-of-states

This shows where a sequence falls based on its fraction of positively and negatively charged residues.

```{eval-rst}
.. plot::
   :context: close-figs
   :filename-prefix: diagram-of-states
   :alt: Diagram of states with alpha-synuclein marked as a point

   SeqOb.show_phaseDiagramPlot(label="a-synuclein")
```

### Uversky plot

This shows where a sequence falls based on its mean net charge and mean hydropathy. The line between folded and natively unfolded proteins is `<R> = 2.785<H> - 1.151`, where `<R>` is the mean net charge and `<H>` is the mean hydropathy.

```{eval-rst}
.. plot::
   :context: close-figs
   :filename-prefix: uversky
   :alt: Uversky plot with alpha-synuclein marked as a point

   SeqOb.show_uverskyPlot(label="a-synuclein")
```

### Plots along the sequence

These plots show the mean value of a property in overlapping windows along the sequence. The window size is set using `blobLen`, and is typically 5-7 residues. The options for complexity plots are described in [](sequence_analysis.md).

```{eval-rst}
.. plot::
   :context: close-figs
   :filename-prefix: ncpr
   :alt: Bar plot of the net charge per residue along alpha-synuclein

   SeqOb.show_linearNCPR(blobLen=5)
```

{py:meth}`.save_linearComposition` plots the local density of different types of amino acid. These are fit to a univariate spline to remove noise and make local sequence features more easily identifiable. If `plot_data=True` the raw data are plotted alongside the fit, to ensure the fit captures the relevant sequence features. The plot always uses the default groups of amino acids. To use your own groups, calculate the values with {py:meth}`.get_linear_sequence_composition` and plot them yourself.

## Changing how plots look

The diagram-of-states and Uversky plots share the following options:

Option | Description
:--- | :---
`label` | Text used to label the sequence
`title` | Title of the plot
`legendOn` | Whether the legend for the different regions is included
`xLim` and `yLim` | Largest values on the X and Y axes
`fontSize` | Font size used for the label

If you want to change anything else, most `show_` functions can be given `getFig=True`. They then return a `matplotlib` object instead of displaying the plot.

```python
fig = SeqOb.show_linearNCPR(getFig=True)
fig.ylim([-0.5, 0.5])
fig.savefig("my_ncpr_plot.pdf")
```

## Saving plots

Every `save_` function needs a `filename`, and saves a PNG unless `saveFormat` is set to something else (e.g. `pdf` or `svg`). For publications we recommend using PDF files. Note the extension is not added for you, so should be part of the filename:

```python
SeqOb.save_uverskyPlot("uversky.pdf", saveFormat="pdf")
```

## Plotting several sequences

The {py:mod}`localcider.plots` module is a collection of functions, so there is no need to create an object.

Function | Input
:--- | :---
{py:func}`.show_single_phasePlot`, {py:func}`.save_single_phasePlot` | Fraction of positive residues and fraction of negative residues
{py:func}`.show_multiple_phasePlot`, {py:func}`.save_multiple_phasePlot` | A list of each of these, with one value per sequence
{py:func}`.show_multiple_phasePlot2`, {py:func}`.save_multiple_phasePlot2` | A list of `SequenceParameters` objects
{py:func}`.show_single_uverskyPlot`, {py:func}`.save_single_uverskyPlot` | Hydropathy (normalized to go from 0 to 1) and mean net charge
{py:func}`.show_multiple_uverskyPlot`, {py:func}`.save_multiple_uverskyPlot` | A list of each of these, with one value per sequence
{py:func}`.show_multiple_uverskyPlot2`, {py:func}`.save_multiple_uverskyPlot2` | A list of `SequenceParameters` objects

The values passed to these functions can come from anywhere, so they can also be used to plot previously calculated values or theoretical distributions.

Labels are set using `label_list`, which is a list with one label per sequence. The one exception is `show_multiple_phasePlot`, where this is called `label`.

```{eval-rst}
.. plot::
   :context: close-figs
   :filename-prefix: multiple
   :alt: Diagram of states with a wildtype and a mutant sequence marked as points

   from localcider import plots

   SynWT = SequenceParameters("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAA")
   SynMut = SequenceParameters("MDVFMKGLSKAKEGEEKKAEKTKQGVAEAA")

   plots.show_multiple_phasePlot2([SynWT, SynMut], label_list=["WT", "MUT"])
```
