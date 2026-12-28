"""
Sphinx extension which converts localCIDER's docstrings into reStructuredText.

Most localCIDER docstrings use their own format, which is easy to read using help() but is
not something Sphinx understands:

    INPUT:
    ----------------------------------------
    blobLen  | Size of the sliding window

    OUTPUT:
    ----------------------------------------
    Float with the kappa value

This turns each 'name | description' row into a parameter and the OUTPUT section into a
return value. Docstrings which use the numpy style are left alone, as Sphinx can already read
those.
"""

import re
import textwrap

from sphinx.application import Sphinx

# headings used in localCIDER docstrings
INPUT_HEADING = "INPUT:"
OUTPUT_HEADINGS = ("OUTPUT:", "RETURN:")

# headings which mean a docstring uses the numpy style
NUMPY_HEADINGS = ("Parameters", "Returns", "Raises")

# lines used as dividers (e.g. ------- or *******)
DIVIDER = re.compile(r"^\s*(-{4,}|\*{4,})\s*$")

# rows which describe a parameter (e.g. 'blobLen  | Size of the sliding window'). Single letters
# don't count, as these are used to label the axes of diagrams
PARAMETER_ROW = re.compile(r"^(\w{2,})\s*\|\s*(.*)$")

# text split into columns using spaces
ALIGNED_COLUMNS = re.compile(r"\S {3,}\S")

# characters which mean something in reStructuredText
SPECIAL_CHARACTERS = re.compile(r"([\\*`_|])")

INDENT = "    "


def indent(lines: list[str]) -> list[str]:
    """
    Indent lines by one level, leaving empty lines empty.

    Parameters
    ----------
    lines : list of str
        Lines to indent.

    Returns
    -------
    list of str
        Indented lines.
    """
    return [INDENT + line if line else "" for line in lines]


def split_into_blocks(lines: list[str]) -> list[list[str]]:
    """
    Split lines into blocks of text separated by empty lines or dividers.

    Parameters
    ----------
    lines : list of str
        Lines to split.

    Returns
    -------
    list of list of str
        The lines in each block.
    """
    blocks: list[list[str]] = [[]]
    for line in lines:
        if line.strip() == "" or DIVIDER.match(line):
            blocks.append([])
        else:
            blocks[-1].append(line)
    return [block for block in blocks if block]


def format_preformatted(lines: list[str]) -> list[str]:
    """
    Format text where the spacing between characters matters.

    Parameters
    ----------
    lines : list of str
        Lines of text, which can be empty.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    if not lines:
        return []
    return ["::", ""] + indent(textwrap.dedent("\n".join(lines)).split("\n")) + [""]


def format_text(lines: list[str]) -> list[str]:
    """
    Format general text, where diagrams and columns made using spaces are kept as they are.

    Parameters
    ----------
    lines : list of str
        Lines of text.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    formatted = []
    preformatted: list[str] = []

    for block in split_into_blocks(lines):
        if any(ALIGNED_COLUMNS.search(line) for line in block):
            # collect these so that diagrams which include empty lines are kept together
            preformatted += block + [""]
        else:
            formatted += format_preformatted(preformatted)
            formatted += [SPECIAL_CHARACTERS.sub(r"\\\1", line.strip()) for line in block] + [""]
            preformatted = []

    return formatted + format_preformatted(preformatted)


def format_field(field: str, lines: list[str]) -> list[str]:
    """
    Format a field, such as a parameter or return value.

    Parameters
    ----------
    field : str
        Name of the field (e.g. ':returns:').
    lines : list of str
        Lines of text which describe it.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    return [field] + indent(format_text(lines))


def format_section(lines: list[str]) -> list[str]:
    """
    Format text which may include rows describing parameters.

    A parameter's description carries on until there is a line which isn't indented, although
    a few docstrings start these lines with a | instead.

    Parameters
    ----------
    lines : list of str
        Lines in the section.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    formatted = []
    text: list[str] = []
    parameter = None

    def finish_block() -> list[str]:
        if parameter is None:
            return format_text(text)
        return format_field(":param " + parameter + ":", text)

    for line in lines:
        row = PARAMETER_ROW.match(line)
        if row:
            formatted += finish_block()
            parameter, text = row.group(1), [row.group(2)]
        elif parameter is None or line.strip() == "" or line.startswith((" ", "|")):
            text.append(line.lstrip(" |") if parameter else line)
        else:
            formatted += finish_block()
            parameter, text = None, [line]

    return formatted + finish_block()


def format_docstring(lines: list[str]) -> list[str]:
    """
    Convert a localCIDER docstring into reStructuredText.

    Parameters
    ----------
    lines : list of str
        Lines in the docstring.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    stripped = [line.strip() for line in lines]
    if any(heading in stripped for heading in NUMPY_HEADINGS):
        return lines

    formatted = []
    section: list[str] = []
    is_output = False

    for line in lines + [INPUT_HEADING]:
        if line.strip() == INPUT_HEADING or line.strip() in OUTPUT_HEADINGS:
            formatted += format_field(":returns:", section) if is_output else format_section(section)
            section = []
            is_output = line.strip() in OUTPUT_HEADINGS
        else:
            section.append(line)
    return formatted


def process_docstring(app: Sphinx, what: str, name: str, obj: object, options: object, lines: list[str]) -> None:
    """
    Convert each docstring as Sphinx reads it (this is called by Sphinx).

    Parameters
    ----------
    app : Sphinx
        The Sphinx application.
    what : str
        Type of object the docstring belongs to.
    name : str
        Full name of the object.
    obj : object
        The object itself.
    options : object
        Options given to the autodoc directive.
    lines : list of str
        Lines in the docstring, which are changed in place.
    """
    lines[:] = format_docstring(lines)


def setup(app: Sphinx) -> dict[str, bool]:
    """
    Register this extension with Sphinx.

    Parameters
    ----------
    app : Sphinx
        The Sphinx application.

    Returns
    -------
    dict
        Tells Sphinx this extension works with parallel builds.
    """
    # this has to be loaded first, as it defines the event used below
    app.setup_extension("sphinx.ext.autodoc")
    app.connect("autodoc-process-docstring", process_docstring)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
