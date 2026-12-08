from .preparedecoding_python_bindings import DecodingQuantities
from .preparedecoding_python_bindings import prepareDecoding
from .preparedecoding_python_bindings import Demography
from .preparedecoding_python_bindings import Discretization
from .preparedecoding_python_bindings import Frequencies
from .preparedecoding_python_bindings import save_demography

from typing import Union
import numbers

DEFAULT_MU = 1.65e-8
DEFAULT_SAMPLES = 300


def _is_discretization_pair(pair) -> bool:
    """
    Whether pair has the form [a, b] (or (a, b)), with a a number and b an integer, e.g. [15.0, 2].
    """
    return (
        isinstance(pair, (list, tuple))
        and len(pair) == 2
        and isinstance(pair[0], numbers.Real)
        and isinstance(pair[1], numbers.Integral)
    )


def _validate_discretization(discretization) -> Discretization:
    """
    Build a Discretization from a path to a discretization file, or from a list [[a, b], [c, d], ..., e]: pairs [a, b]
    of an interval size a and a number of intervals b, followed by an optional integer e, the number of additional
    quantiles to calculate. The list may hold only the integer. Its values are checked by the Discretization
    constructor; this checks only its shape.

    :param discretization: the path or the list, which is not modified
    :return: the Discretization
    :raises ValueError: if discretization is neither a string nor a list of that form
    """
    if isinstance(discretization, str):
        return Discretization(discretization)

    if isinstance(discretization, list) and discretization:
        # Copy, so the caller's list is left as it was
        pairs = list(discretization)
        additional = pairs.pop() if isinstance(pairs[-1], numbers.Integral) else 0
        if all(_is_discretization_pair(pair) for pair in pairs):
            return Discretization(pairs, additional)

    raise ValueError(
        f"Invalid discretization {discretization!r}: expected a path to a file, or a list of the form "
        "[[a, b], [c, d], e], where each pair [a, b] is an interval size and a number of intervals, e.g. [15.0, 2], "
        "and e is an optional number of additional quantiles to calculate."
    )


def prepare_decoding(
        demography: str,
        discretization: Union[list, str],
        frequencies: str,
        csfs_file: str = "",
        file_root: str = "",
        samples: int = DEFAULT_SAMPLES,
        mutation_rate: float = DEFAULT_MU,

) -> DecodingQuantities:
    """
    Calculate decoding quantities. If a csfs_file is specified, the precalculated CSFS will be used. If no csfs_file is
    specified, CSFS will be calculated.

    :param demography: the demographic file or code (e.g. 'CEU')
    :param discretization: the discretization file or discretization quantile information
    :param frequencies: the frequencies file, or built-in (e.g. 'UKBB')
    :param csfs_file: optional file containing precalculated CSFS, computed with the same demography, discretization,
        mutation rate and number of samples (default, CSFS will be calculated at runtime)
    :param file_root: not supported: frequencies can't yet be calculated from haps files, so give frequencies
    :param samples: number of samples (default 300)
    :param mutation_rate: the mutation rate (default 1.65e-8)
    :return: a decoding quantities object
    """
    return prepareDecoding(
        demography=Demography(demography),
        discretization=_validate_discretization(discretization),
        frequencies=Frequencies(frequencies, samples),
        csfs_file=csfs_file,
        file_root=file_root,
        samples=samples,
        mut_rate=mutation_rate,
    )
