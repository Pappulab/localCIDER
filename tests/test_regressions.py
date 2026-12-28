"""
   !--------------------------------------------------------------------------!
   ! LICENSE INFO:                                                            !
   !--------------------------------------------------------------------------!
   !    This file is part of localCIDER.                                      !
   !                                                                          !
   !    Copyright (C) 2014 - 2027                                             !
   !    The localCIDER development team (current and former contributors)     !
   !    Alex Holehouse, James Ahad, Rahul K. Das.                             !
   !                                                                          !
   !    localCIDER was developed in the lab of Rohit Pappu at Washington      !
   !    University in St. Louis. Please see the website for citation          !
   !    information:                                                          !
   !                                                                          !
   !    http://pappulab.github.io/localCIDER/                                 !
   !                                                                          !
   !    For more information please see the Pappu lab website:                !
   !                                                                          !
   !    http://pappulab.wustl.edu/                                            !
   !                                                                          !
   !    localCIDER is free software: you can redistribute it and/or modify    !
   !    it under the terms of the GNU General Public License as published by  !
   !    the Free Software Foundation, either version 3 of the License, or     !
   !    (at your option) any later version.                                   !
   !                                                                          !
   !    localCIDER is distributed in the hope that it will be useful,         !
   !    but WITHOUT ANY WARRANTY; without even the implied warranty of        !
   !    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         !
   !    GNU General Public License for more details.                          !
   !                                                                          !
   !    You should have received a copy of the GNU General Public License     !
   !    along with localCIDER.  If not, see <http://www.gnu.org/licenses/>.   !
   !--------------------------------------------------------------------------!
   ! AUTHORSHIP INFO:                                                         !
   !--------------------------------------------------------------------------!
   !                                                                          !
   ! MAIN AUTHOR:   Alex Holehouse                                            !
   !                                                                          !
   !--------------------------------------------------------------------------!


   Tests which make sure bugs we've already fixed stay fixed. See changelog.md for a
   description of each bug.


"""

import os
import sys
import tempfile
import types
import unittest
from unittest import mock

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from localcider import plots
from localcider.backend import backendtools, plotting
from localcider.backend.keyfile import KeyFile
from localcider.backend.localciderExceptions import (
    KeyFileException,
    SequenceException,
    WLException,
)
from localcider.backend.seqfileparser import SequenceFileParser
from localcider.backend.sequence import Sequence
from localcider.backend.wang_landau import WangLandauMachine
from localcider.sequenceParameters import SequenceParameters
from localcider.sequencePermutants import SequencePermutants

# first 62 residues of alpha-synuclein
SYNUCLEIN = "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQ"

# short and charge-rich, so Wang-Landau runs converge in a few seconds
WANG_LANDAU_SEQUENCE = "EKGSEKDSAGKKEESTKGDEKAGSEKKDEGSTAKEDKGE"

# number of times each (random) sequence permutation is repeated
NUMBER_OF_MOVES = 50

def write_file(filename: str, contents: str) -> str:
    """
    Write a string to a file.

    Parameters
    ----------
    filename : str
        Name of the file to write.
    contents : str
        Text written to the file.

    Returns
    -------
    str
        The filename passed in, so this can be used inline.
    """
    with open(filename, "w") as file_handle:
        file_handle.write(contents)
    return filename


class RegressionTestCase(unittest.TestCase):
    """Base class which runs each test in its own temporary directory."""

    def setUp(self) -> None:
        """Move into a new temporary directory."""
        original_directory = os.getcwd()
        temporary_directory = tempfile.TemporaryDirectory()
        self.addCleanup(temporary_directory.cleanup)
        self.addCleanup(os.chdir, original_directory)
        self.addCleanup(plt.close, "all")
        os.chdir(temporary_directory.name)


class TestSequenceRegressions(RegressionTestCase):
    """Bugs in the sequence analysis code."""

    def test_empty_sequences_raise_sequence_exception(self) -> None:
        """Empty input used to give a ZeroDivisionError or an unusable object."""
        with self.assertRaises(SequenceException):
            SequenceParameters("   ")
        with self.assertRaises(SequenceException):
            SequencePermutants()

    def test_sequence_can_be_built_with_a_charge_pattern(self) -> None:
        """Comparing a numpy charge pattern with [] raises a ValueError in numpy 1.25 and up."""
        original = Sequence(SYNUCLEIN)
        rebuilt = Sequence(SYNUCLEIN, original.deltaMax(), original.chargePattern)
        self.assertAlmostEqual(rebuilt.kappa(), original.kappa())

    def test_delta_max_sequence_after_kappa(self) -> None:
        """The deltaMax sequence used to be None if kappa had already been calculated."""
        params = SequenceParameters(SYNUCLEIN)
        params.get_kappa()
        delta_max, permutant = params.get_deltaMax(True)
        self.assertEqual(sorted(permutant), sorted(SYNUCLEIN))
        self.assertAlmostEqual(SequenceParameters(permutant).get_delta(), delta_max)

    def test_out_of_range_phosphosites_are_ignored(self) -> None:
        """Site 0 used to set the last residue, and sites past the end raised an IndexError."""
        params = SequenceParameters("KKSKKS")
        params.set_phosphosites([0, 3, 99])
        self.assertEqual(params.get_phosphosites(), [3])

    def test_number_of_phosphostates_does_not_overflow(self) -> None:
        """64 or more phosphosites used to give 0 phosphostates."""
        number_of_sites = 70
        sequence = Sequence("S" * number_of_sites)
        sequence.setPhosPhoSites(list(range(1, number_of_sites + 1)))
        self.assertEqual(sequence.calculateNumberDifferentPhosphoStates(), 2**number_of_sites)

    def test_linear_ncpr_checks_window_size(self) -> None:
        """A window longer than the sequence should raise, as it does for the FCR."""
        with self.assertRaises(SequenceException):
            SequenceParameters("KEKE").get_linear_NCPR(10)

    def test_linear_compositions_leaves_groups_unchanged(self) -> None:
        """The default groups used to be added to the list passed in."""
        groups = []
        Sequence(SYNUCLEIN).linearCompositions(5, groups)
        self.assertEqual(groups, [])

    def test_colour_palette_ignores_case(self) -> None:
        """Colour names are documented as being case insensitive."""
        palette = {residue: "Black" for residue in "ACDEFGHIKLMNPQRSTVWY"}
        SequenceParameters(SYNUCLEIN).set_HTMLColorResiduePalette(palette)

    def test_sequence_files_can_be_lowercase(self) -> None:
        """Sequence files should be as forgiving as sequences passed as strings."""
        filename = write_file("lowercase.fasta", ">header\nmdvk\tee\n")
        self.assertEqual(SequenceFileParser().parseSeqFile(filename), "MDVKEE")

    def test_compfile_contains_percentages(self) -> None:
        """Fractions used to be written with a % sign (0.75%, rather than 75.0%)."""
        SequenceParameters("AAAK").write_compfile("compfile")
        with open("compfile") as file_handle:
            compositions = dict(line.split() for line in file_handle if line.strip().endswith("%"))
        self.assertEqual(compositions["A"], "75.0%")
        self.assertEqual(compositions["K"], "25.0%")

    def test_linguistic_complexity_can_reach_one(self) -> None:
        """A window where every word is unique should have an LC complexity of 1."""
        complexity = SequenceParameters("ACDEFGHIKL").get_linear_complexity("LC", blobLen=10, wordSize=3)[1]
        np.testing.assert_allclose(complexity, 1.0)

    def test_linguistic_complexity_known_value(self) -> None:
        """AGAGAGAGAG has 2 unique 3-residue words (AGA, GAG) out of a possible 8."""
        complexity = SequenceParameters("AGAGAGAGAG").get_linear_complexity("LC", blobLen=10, wordSize=3)[1]
        np.testing.assert_allclose(complexity, 2 / 8)

    def test_data_file_path_exists(self) -> None:
        """The path used to be built relative to a folder which doesn't exist."""
        path = backendtools.return_absolute_datafile_path("aminoacids.py")
        self.assertTrue(os.path.isfile(path))


class TestPermutationRegressions(RegressionTestCase):
    """Bugs in the moves which permute a sequence."""

    def test_moves_respect_frozen_residues(self) -> None:
        """Block swaps and cluster moves used to ignore frozen residues."""
        frozen = set(range(20))
        sequence = Sequence(SYNUCLEIN)
        for move in ["full_shuffle", "swapRandChargeRes", "permute_block_swap", "permute_cluster_charges"]:
            for _ in range(NUMBER_OF_MOVES):
                permuted = getattr(sequence, move)(frozen).seq
                self.assertEqual(permuted[:20], SYNUCLEIN[:20], move)
                self.assertEqual(sorted(permuted), sorted(SYNUCLEIN), move)

    def test_moves_change_the_sequence(self) -> None:
        """Every move should be able to generate new sequences."""
        sequence = Sequence(SYNUCLEIN)
        for move in ["full_shuffle", "swapRandChargeRes", "permute_block_swap", "permute_cluster_charges"]:
            permuted = {getattr(sequence, move)().seq for _ in range(NUMBER_OF_MOVES)}
            self.assertGreater(len(permuted), 1, move)

    def test_cluster_move_stops_for_sequences_with_one_charge_type(self) -> None:
        """No permutation can change delta here, so this used to loop forever."""
        with self.assertRaises(SequenceException):
            Sequence("KKKKKKKKKK").permute_cluster_charges()


class TestPlottingRegressions(RegressionTestCase):
    """Bugs in the plotting code."""

    def test_uversky_boundary(self) -> None:
        """The boundary is <R> = 2.785<H> - 1.151, with <R> on the X axis and <H> on the Y axis."""
        plot = SequenceParameters(SYNUCLEIN).show_uverskyPlot(getFig=True)
        folded_and_unfolded_regions = plot.gca().patches
        self.assertEqual(len(folded_and_unfolded_regions), 2)
        for region in folded_and_unfolded_regions:
            # the corners which aren't also corners of the plot are the ends of the boundary
            boundary = np.array([corner for corner in region.get_xy() if 0 < corner[1] < 1])
            self.assertEqual(len(boundary), 2)
            np.testing.assert_allclose(boundary[:, 0], 2.785 * boundary[:, 1] - 1.151, atol=1e-6)

    def test_phase_diagram_figure_is_returned(self) -> None:
        """getFig=True used to return None."""
        self.assertIsNotNone(SequenceParameters(SYNUCLEIN).show_phaseDiagramPlot(getFig=True))

    def test_multiple_phase_plot_without_labels(self) -> None:
        """The default label only worked for a single sequence."""
        plots.show_multiple_phasePlot([0.1, 0.2], [0.1, 0.2], getFig=True)

    def test_multiple_uversky_plot_save_format(self) -> None:
        """saveFormat used to be ignored, so a PNG was always written."""
        sequences = [SequenceParameters(SYNUCLEIN), SequenceParameters(WANG_LANDAU_SEQUENCE)]
        plots.save_multiple_uverskyPlot2(sequences, "uversky.pdf", saveFormat="pdf")
        with open("uversky.pdf", "rb") as file_handle:
            self.assertEqual(file_handle.read(4), b"%PDF")

    def test_backend_linear_hydropathy_plots(self) -> None:
        """One of these raised a NameError and the other ignored getFig."""
        plotting.save_linearHydropathy(Sequence(SYNUCLEIN), 5, "hydropathy.png")
        self.assertTrue(os.path.isfile("hydropathy.png"))
        self.assertIsNotNone(plotting.show_linearHydropathy(Sequence(SYNUCLEIN), 5, True))

    def test_font_settings_do_not_carry_over_between_plots(self) -> None:
        """Plots along the sequence used to change the font size of every plot made afterwards."""
        params = SequenceParameters(SYNUCLEIN)
        original_settings = dict(matplotlib.rcParams)
        params.save_linearNCPR("ncpr.png")
        params.save_linearComplexity("complexity.png")
        params.save_linearComposition("composition.png")
        self.assertEqual(dict(matplotlib.rcParams), original_settings)

    def test_repeated_plots_are_identical(self) -> None:
        """Tick labels used to be larger in the second plot than in the first."""
        params = SequenceParameters(SYNUCLEIN)
        for save_function in [params.save_linearNCPR, params.save_linearComplexity]:
            save_function("first.png")
            save_function("second.png")
            with open("first.png", "rb") as first, open("second.png", "rb") as second:
                self.assertEqual(first.read(), second.read())

    def test_plot_nardini_zscores_can_be_called_from_an_object(self) -> None:
        """This function was missing self. A stand-in is used so nardini doesn't have to be installed."""
        plot_function = mock.Mock()
        nardini = types.ModuleType("nardini")
        nardini_plotting = types.ModuleType("nardini.plotting")
        nardini_plotting.plot_zscore_matrix = plot_function
        nardini.plotting = nardini_plotting
        arguments = ("name", [1.0], ["pol"], 0, "savename", False)
        with mock.patch.dict(sys.modules, {"nardini": nardini, "nardini.plotting": nardini_plotting}):
            SequenceParameters(SYNUCLEIN).plot_nardini_zscores(*arguments)
        plot_function.assert_called_once_with(*arguments)


class TestWangLandauRegressions(RegressionTestCase):
    """Bugs in the Wang-Landau code and the files used to set it up."""

    def setUp(self) -> None:
        """Make the output directory, which has to exist before a Wang-Landau run starts."""
        super().setUp()
        os.mkdir("output")

    def read_keyfile(self, settings: str) -> KeyFile:
        """
        Write and parse a keyfile.

        Parameters
        ----------
        settings : str
            Lines added to the keyfile after the (required) sequence file and output directory.

        Returns
        -------
        KeyFile
            The parsed keyfile.
        """
        write_file("sequence.txt", SYNUCLEIN)
        return KeyFile(write_file("keyfile.txt", "SEQFILE sequence.txt\nOUTDIR output\n" + settings))

    def read_freezefile(self, contents: str) -> set[int]:
        """
        Write and parse a freeze file.

        Parameters
        ----------
        contents : str
            Contents of the freeze file.

        Returns
        -------
        set of int
            Frozen positions, indexed from 0.
        """
        machine = WangLandauMachine(WANG_LANDAU_SEQUENCE, "output", set(), nbins=5, binmin=0.0, binmax=0.5)
        return machine.parseFreezeFile(write_file("freezefile.txt", contents))

    def check_logged_sequences(self, frozen: set[int]) -> None:
        """
        Check the sequences visited are permutants of the input with the frozen residues in place.

        Parameters
        ----------
        frozen : set of int
            Frozen positions, indexed from 0.
        """
        with open(os.path.join("output", "seqlog.txt")) as file_handle:
            visited = [line.split("\t")[1].strip() for line in file_handle.readlines()[1:] if line.strip()]
        self.assertGreater(len(visited), 0)
        for sequence in visited:
            self.assertEqual(sorted(sequence), sorted(WANG_LANDAU_SEQUENCE))
            for position in frozen:
                self.assertEqual(sequence[position], WANG_LANDAU_SEQUENCE[position])

    def test_keyfile_defaults(self) -> None:
        """The default Wang-Landau type used to be overwritten with an empty string."""
        self.assertEqual(self.read_keyfile("").get_WL_type(), "ZOOM")

    def test_keyfile_numbers(self) -> None:
        """Numbers used to be stored as strings, and columns could only be split by one space."""
        keyfile = self.read_keyfile("BIN_MIN    0.1\nNUMBER_OF_BINS\t5\n")
        self.assertEqual(keyfile.get_bin_min(), 0.1)
        self.assertEqual(keyfile.get_num_bins(), 5)
        self.assertIsInstance(keyfile.get_num_bins(), int)
        with self.assertRaises(KeyFileException):
            self.read_keyfile("NUMBER_OF_BINS 5.5\n")

    def test_freezefile(self) -> None:
        """Blank lines raised an IndexError, and positions were compared as strings (so 9 > 10)."""
        frozen = self.read_freezefile("# comment\n\n1 3\n9 10 # inline comment\n")
        self.assertEqual(frozen, {0, 1, 2, 8, 9})
        with self.assertRaises(WLException):
            self.read_freezefile("5 2\n")

    def test_normal_run(self) -> None:
        """Every Wang-Landau move used to raise a ValueError with a recent numpy."""
        for frozen in [set(), {0, 1, 2, 3, 20, 21}]:
            machine = WangLandauMachine(
                WANG_LANDAU_SEQUENCE, "output", frozen, nbins=5, binmin=0.0, binmax=0.5,
                flatchk=1000, flatcrit=0.5, convergence=1.7, WL_type="NORMAL")
            machine.run()
            self.check_logged_sequences(frozen)

    def test_zoom_run(self) -> None:
        """run() used to call a function which doesn't exist for the ZOOM algorithm."""
        machine = WangLandauMachine(
            WANG_LANDAU_SEQUENCE, "output", nbins=6, flatchk=300, flatcrit=0.3, convergence=2.0, WL_type="ZOOM")
        machine.run()
        self.check_logged_sequences(set())

    def test_permutant_generator(self) -> None:
        """This crashed before finishing, and never returned the sequences it generated."""
        sequences_per_bin = 5
        machine = WangLandauMachine(
            WANG_LANDAU_SEQUENCE, "output", nbins=3, binmin=0.0, binmax=0.3, WL_type="NORMAL")
        filled_bins = [sequences for sequences in machine.run_permutant_generator(sequences_per_bin) if sequences]
        self.assertEqual([len(sequences) for sequences in filled_bins], [sequences_per_bin] * 3)
        for sequence in filled_bins[0]:
            self.assertEqual(sorted(sequence), sorted(WANG_LANDAU_SEQUENCE))


if __name__ == "__main__":
    unittest.main()
