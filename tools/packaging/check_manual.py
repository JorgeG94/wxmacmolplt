#!/usr/bin/env python3
"""Checks that a packaged manual is complete.

    check_manual.py RESOURCE_DIR

RESOURCE_DIR must hold MacMolPlt_Manual.html, and every relative href and src
in it and in Manual_pages/*.html must name a file inside RESOURCE_DIR, with the
same letter case.
"""

import glob
import os
import sys
import urllib.parse
from html.parser import HTMLParser

MANUAL = "MacMolPlt_Manual.html"


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.found = []  # (line, value)

    def handle_starttag(self, tag, attrs):
        for name, value in attrs:
            if name in ("href", "src") and value:
                self.found.append((self.getpos()[0], value))


def exists_exactly(root, relative):
    """os.path.isfile, but case sensitive on every file system."""
    for part in relative.split(os.sep):
        if not os.path.isdir(root) or part not in os.listdir(root):
            return False
        root = os.path.join(root, part)
    return os.path.isfile(root)


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: check_manual.py RESOURCE_DIR")
    root = os.path.abspath(sys.argv[1])
    if not os.path.isfile(os.path.join(root, MANUAL)):
        sys.exit("check_manual: no %s in %s" % (MANUAL, root))
    pages = [os.path.join(root, MANUAL)]
    pages += sorted(glob.glob(os.path.join(glob.escape(root), "Manual_pages", "*.html")))
    broken, checked = [], 0
    for page in pages:
        parser = Links()
        # The older pages are not UTF-8; their links are ASCII.
        with open(page, encoding="latin-1") as stream:
            parser.feed(stream.read())
        for line, value in parser.found:
            url = urllib.parse.urlsplit(value.strip())
            if url.scheme or url.netloc or not url.path:
                continue  # another site, mail, or an anchor in the same page
            checked += 1
            target = os.path.normpath(os.path.join(os.path.dirname(page),
                                                   urllib.parse.unquote(url.path)))
            relative = os.path.relpath(target, root)
            if (url.path.startswith("/") or relative.startswith("..")
                    or not exists_exactly(root, relative)):
                broken.append("%s:%d: %s" % (os.path.relpath(page, root), line, value))
    if broken:
        sys.exit("check_manual: broken links:\n" + "\n".join(broken))
    print("check_manual: %d pages, %d relative links resolve" % (len(pages), checked))


if __name__ == "__main__":
    main()
