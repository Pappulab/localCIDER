# Examples

## Calculate a bunch of parameters associated with a sequence I found on the internet

```python
from localcider.sequenceParameters import SequenceParameters

# define my internet sequence and create a new SequenceParameters object with it
internetSequence = "VAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDP"
SeqOb = SequenceParameters(internetSequence)

# Let's get some parameters!
SeqOb.get_kappa()                        # 0.1960

SeqOb.get_fraction_negative()            # 0.1818

SeqOb.get_fraction_positive()            # 0.0909

SeqOb.get_fraction_disorder_promoting()  # 0.75

SeqOb.get_amino_acid_fractions()         # {'A': 0.1364, 'C': 0.0, 'D': 0.0682, ...}
```

## Get a list of kappa values for a directory of FASTA files

FASTA files are defined as having the following structure:

```text
> Header, preceded by a '>' character
SEQUENCESEQUENCESEQUENCESEQUENCESEQUENCESEQUENCE
SEQUENCESEQUENCESEQUENCESEQUENCESEQUENCESEQUENCE
SEQUENCESEQUENCESEQUENCESEQUENCESEQUENCESEQUENCE
```

Let's imagine we have a directory with 10 FASTA files (`seq0.fasta`, `seq1.fasta`, ..., `seq9.fasta`). The following script will calculate the kappa of all such sequences.

```python
# import a few things...
import os
from localcider.sequenceParameters import SequenceParameters

# filelist is now a list of each file in the current directory
filelist = os.listdir(".")

# create an empty list
list_of_SeqObs = []

# populate that list with SequenceParameters objects, which we construct from the
# sequence found in each file
for filename in filelist:
    list_of_SeqObs.append(SequenceParameters(sequenceFile=filename))

# print kappa for each sequence
for SeqOb in list_of_SeqObs:
    print(SeqOb.get_kappa())
```

Uh oh! One of our sequence files has an amino acid "X" in it - this isn't a canonical amino acid, so triggers a {py:exc}`.SequenceFileParserException`. We actually just want to skip any such files, so we change the code above slightly. Specifically, let's change the for-loop that loops over each file:

```python
# NOTE - we now import the whole localcider module to give us access
# to the exception classes
import localcider

for filename in filelist:
    try:
        list_of_SeqObs.append(SequenceParameters(sequenceFile=filename))
    except localcider.SequenceFileParserException:
        # if we encounter a file parsing error just skip that sequence
        continue
```

## Plot two sequences on a single diagram-of-states

```python
# import the plots module
from localcider import plots

# import the SequenceParameters class from the sequenceParameters module
from localcider.sequenceParameters import SequenceParameters

# create two SequenceParameters objects
SynWT = SequenceParameters("MDVFMKGLSKAKEGVVAAAEKTKQGVAEAA")
SynMut = SequenceParameters("MDVFMKGLSKAKEGEEKKAEKTKQGVAEAA")

# show this on the screen
plots.show_multiple_phasePlot2([SynWT, SynMut], label_list=['WT', 'MUT'])

# save an Uversky plot to a file
plots.save_multiple_uverskyPlot2([SynWT, SynMut], 'example.png', label_list=['WT', 'MUT'])
```
