"""Publish Sphinx articles with Zensical navigation and search."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

from bs4 import BeautifulSoup


def write_article(app, name, template, context, doctree):
    """Keep Sphinx cross-references and expose section headings to Zensical."""
    if doctree is None or app.builder.name != "html":
        return
    body = BeautifulSoup(context["body"], "html.parser")
    for link in body.select(".headerlink"):
        link.decompose()
    for table in body.select("table.docutils"):
        # The theme only decorates tables without a class attribute.
        del table["class"]
    for pre in body.select(".highlight pre"):
        code = body.new_tag("code")
        code.extend(list(pre.contents))
        pre.append(code)
    for section in body.select("section"):
        heading = section.find(re.compile("^h[1-6]$"), recursive=False)
        if heading and section.get("id"):
            heading["id"] = section["id"]
        section.unwrap()
    blocks = []
    for node in body.contents:
        if not str(node).strip():
            continue
        if node.name in ("h1", "h2", "h3", "h4") and node.has_attr("id"):
            level = int(node.name[1])
            blocks.append(f'{"#" * level} {node.get_text()} {{ #{node["id"]} }}')
        else:
            blocks.append(str(node))
    target = Path(app.doctreedir) / "zensical" / "docs" / (name + ".md")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n\n".join(blocks), encoding="utf-8")


def publish(app, exception):
    """Retain the original .html URLs, source links and notebook figures."""
    if exception or app.builder.name != "html":
        return
    work = Path(app.doctreedir) / "zensical"
    src = Path(app.srcdir)
    shutil.copyfile(src / "zensical.toml", work / "zensical.toml")
    for asset in ("auralis.css", "auralis.svg", "sections.js"):
        shutil.copyfile(src / "_static" / asset, work / "docs" / asset)
    command = [sys.executable, "-m", "zensical", "build", "--clean", "--strict"]
    subprocess.run(command, cwd=work, check=True)
    shutil.copytree(work / "site", app.outdir, dirs_exist_ok=True)
