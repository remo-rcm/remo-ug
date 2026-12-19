import re
from pathlib import Path

from pybtex.database import parse_file


_BIB_PATH = Path(__file__).parents[1] / "docs/technical-reference/references.bib"
_CITATION_KEYS = parse_file(_BIB_PATH).entries
_FOOTNOTE_REFERENCE = re.compile(r"\[\^([^\]]+)\](?!:)")


def on_page_markdown(markdown, page, config, files):
    return _FOOTNOTE_REFERENCE.sub(
        lambda match: "" if match.group(1) in _CITATION_KEYS else match.group(0),
        markdown,
    )


on_page_markdown.priority = -100