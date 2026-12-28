# FAQ

## I get a kappa value greater than 1?!

Kappa is a ratio of your sequence's delta over the maximum possible value for a sequence of that composition. The original mechanism for computing the maximum delta value was using Monte Carlo simulations, but this is *extremely* computationally expensive. To avoid this we developed a deterministic algorithm that uses a number of rule-based heuristics. During early testing of these heuristics there were examples of kappa values being greater than 1, which indicates that these heuristics have failed.

As of Fall 2015 we have run many millions of disordered sequences without encountering sequences with a kappa > 1. However, should you encounter a sequence with a kappa value greater than 1 PLEASE [let us know](https://github.com/Pappulab/localCIDER/issues), as it represents a very rare edge case that we haven't encountered in our testing.

## I want to run localCIDER on a cluster which has no display

This works, but use the `save_` plotting functions rather than the `show_` functions. If `matplotlib` complains that there is no display then tell it not to use one before running your analysis:

    export MPLBACKEND=Agg

## Why don't I see any warnings?

By default localCIDER does not print warnings or status messages. For example, if you use `set_phosphosites()` with a position which isn't a Ser, Thr or Tyr then it is skipped without a message. Use `get_phosphosites()` to check which positions were set.

## Can I use Python 2?

No. Python 2 support was removed in version 0.1.15.
