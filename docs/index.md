# localCIDER

**localCIDER** is a Python package for calculating and plotting parameters associated with intrinsically disordered proteins and regions (IDPs and IDRs). It is the backend for [CIDER](http://pappulab.wustl.edu/CIDER) (**C**lassification of **I**ntrinsically **D**isordered **E**nsemble **R**egions), a webserver developed by the [Pappu lab](http://pappulab.wustl.edu/) at Washington University in St. Louis.

```{eval-rst}
.. plot::
   :alt: Diagram of states with alpha-synuclein marked as a point

   from localcider.sequenceParameters import SequenceParameters

   # the first 30 residues of alpha-synuclein
   SeqOb = SequenceParameters("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAA")

   SeqOb.get_kappa()
   SeqOb.show_phaseDiagramPlot(label="synuclein (1-30)")
```

## localCIDER vs. CIDER?

**CIDER** is useful if you want to quickly calculate some parameters on the fly. HOWEVER, for a large number of sequences we recommend you use **localCIDER** and carry out the computation locally. This lets you take advantage of:

* Your own local infrastructure
* The ability to programmatically create analysis pipelines
* The fact you can operate independently of the CIDER webserver

It also means that lots of people can analyze lots of sequences at once without slowing down the webserver for everyone else.

If there's a type of analysis you use frequently and you think other users would appreciate, we'd be happy to build this in to localCIDER.

```{toctree}
:caption: User guide
:maxdepth: 2

installation
getting_started
sequence_analysis
plotting
examples
faq
```

```{toctree}
:caption: API reference
:maxdepth: 1

api/sequenceParameters
api/plots
api/exceptions
```

```{toctree}
:caption: About
:maxdepth: 1

changelog
references
about
```
