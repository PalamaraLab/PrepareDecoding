"""
Tests of the Python API. The DecodingQuantities properties are checked against the decoding quantities file the same
object writes, read back with asmc.preparedecoding.decoding_quantities: the regression test compares only the files, so
a property bound to the wrong quantity would go unnoticed there.
"""

import copy

import numpy as np
import pytest

from asmc.preparedecoding import Discretization, prepare_decoding
from asmc.preparedecoding import _validate_discretization
from asmc.preparedecoding.decoding_quantities import DecodingQuantities as DecodingQuantitiesFile

# A small model that takes a few seconds: built-in demography and frequencies (which need a sample size in
# {50, 100, 200, 300}), with 5 fixed intervals of 30 generations and 5 additional quantiles of the coalescent
# distribution, which make 11 intervals
DISCRETIZATION = [[30.0, 5], 5]
SAMPLES = 50
MUTATION_RATE = 1.65e-8

# Vectors and matrices are written with 16 significant digits, and expected times with 12 decimal places
RTOL = 1e-14


@pytest.fixture(scope="module")
def dq():
    return prepare_decoding(
        demography="CEU",
        discretization=DISCRETIZATION,
        frequencies="UKBB",
        samples=SAMPLES,
        mutation_rate=MUTATION_RATE,
    )


@pytest.fixture(scope="module")
def dq_file(dq, tmp_path_factory):
    """The sections of the decoding quantities file dq writes, as parsed by DecodingQuantitiesFile, by section name"""
    file_root = tmp_path_factory.mktemp("decoding_quantities") / "test"
    dq.save_decoding_quantities(str(file_root))
    return DecodingQuantitiesFile(f"{file_root}.decodingQuantities.gz").data


def test_parameters(dq, dq_file):
    assert dq.states == dq_file["States"]
    assert dq.samples == dq_file["CSFSSamples"] == SAMPLES
    assert dq.mu == MUTATION_RATE


@pytest.mark.parametrize(
    "attribute, section",
    [("times", "TimeVector"), ("sizes", "SizeVector"), ("columnRatios", "ColumnRatios")],
)
def test_vector(dq, dq_file, attribute, section):
    np.testing.assert_allclose(np.asarray(getattr(dq, attribute)), dq_file[section], rtol=RTOL)


def test_discretization_and_expected_times(dq, dq_file):
    discretization = np.asarray(dq.discretization())
    np.testing.assert_array_equal(discretization, dq_file["Discretization"])
    np.testing.assert_allclose(np.asarray(dq.expectedTimes), dq_file["ExpectedTimes"], rtol=1e-12)

    # 0, the 5 fixed boundaries, the 5 additional boundaries from the coalescent distribution, then infinity
    assert len(discretization) == 12
    np.testing.assert_array_equal(discretization[:6], [0.0, 30.0, 60.0, 90.0, 120.0, 150.0])
    assert np.isinf(discretization[-1])


@pytest.mark.parametrize(
    "attribute, section",
    [("classicEmission", "ClassicEmission"), ("compressedEmission", "CompressedAscertainedEmission")],
)
def test_emission_table(dq, dq_file, attribute, section):
    # The file holds a single table under each heading
    (file_table,) = dq_file[section]
    np.testing.assert_allclose(np.asarray(getattr(dq, attribute)), file_table, rtol=RTOL)


@pytest.mark.parametrize(
    "attribute, section",
    [
        ("CSFS", "CSFS"),
        ("foldedCSFS", "FoldedCSFS"),
        ("ascertainedCSFS", "AscertainedCSFS"),
        ("foldedAscertainedCSFS", "FoldedAscertainedCSFS"),
    ],
)
def test_csfs(dq, dq_file, attribute, section):
    # The property maps each interval's start time to a matrix indexed [distinguished, undistinguished]. The file has
    # a block for each undistinguished index, with a row for each distinguished index (only the first 2 when folded)
    # and a column for each interval: file_csfs[undistinguished, distinguished, interval].
    file_csfs = dq_file[section]
    matrices = [np.asarray(entry.csfs) for entry in getattr(dq, attribute).values()]
    csfs = np.stack(matrices, axis=-1).transpose(1, 0, 2)
    np.testing.assert_array_equal(csfs[:, : file_csfs.shape[1], :], file_csfs)


@pytest.mark.parametrize(
    "attribute, section",
    [("rowRatioVectors", "RowRatios"), ("Uvectors", "Uvectors"), ("Bvectors", "Bvectors"), ("Dvectors", "Dvectors")],
)
def test_vectors_by_genetic_distance(dq, dq_file, attribute, section):
    # The file has a row for each genetic distance: the distance, then the vector
    vectors = getattr(dq, attribute)
    genetic_distances = list(dq.geneticDistances)
    assert len(vectors) == len(dq_file[section]) == len(genetic_distances)
    for vector, genetic_distance, (file_distance, file_vector) in zip(vectors, genetic_distances, dq_file[section]):
        assert file_distance == genetic_distance
        np.testing.assert_allclose(np.asarray(vector), file_vector, rtol=RTOL)


def test_homozygous_emissions(dq, dq_file):
    # The file has a row for each physical distance: the distance, then the first row of the emission matrix
    emissions = dq.homozygousEmissions
    physical_distances = list(dq.physDistances)
    assert len(emissions) == len(dq_file["HomozygousEmissions"]) == len(physical_distances)
    for emission, physical_distance, (file_distance, file_row) in zip(
        emissions, physical_distances, dq_file["HomozygousEmissions"]
    ):
        assert file_distance == physical_distance
        np.testing.assert_allclose(np.asarray(emission)[0], file_row, rtol=RTOL)


@pytest.mark.parametrize(
    "discretization",
    [[[30.0, 5]], [[30, 5], [100.0, 2]], [(30.0, 5)], [[30.0, 5], 5], [5]],
)
def test_valid_discretization(discretization):
    original = copy.deepcopy(discretization)
    assert isinstance(_validate_discretization(discretization), Discretization)
    assert discretization == original


@pytest.mark.parametrize(
    "discretization",
    [
        [],
        [[30.0, 5, 1]],
        [[30.0]],
        [["30", 5]],
        [[30.0, 5.0]],
        [[30.0, 5], 5.0],
        ((30.0, 5),),
        30,
    ],
)
def test_invalid_discretization(discretization):
    with pytest.raises(ValueError, match="Invalid discretization"):
        _validate_discretization(discretization)
