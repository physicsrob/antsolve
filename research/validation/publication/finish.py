"""Retain tags, embedded fonts and internal anchors. Add page-numbered PDF outlines."""

import pikepdf
from bs4 import BeautifulSoup

from .version import rev

files = {"catalog": "NEC-Neo-antenna-accuracy.pdf", "brief": "NEC-Neo-brief.pdf"}


def finish(work, name):
    doc = BeautifulSoup((work / (name + ".html")).read_text(), "html.parser")
    with pikepdf.open(work / (name + ".raw.pdf")) as pdf:
        pdf.docinfo["/Title"] = doc.title.get_text()
        pdf.docinfo["/Author"] = "NEC-Neo project"
        pdf.docinfo["/Subject"] = (
            f"NEC-2, OpenNEC and NEC-Neo Modern compared with published measurements. December 2026, revision {rev}."
        )
        pdf.docinfo["/Keywords"] = (
            "Antenna validation, NEC-2, OpenNEC, NEC-Neo Modern, empirical data, wire antennas, dielectric scattering"
        )
        pdf.Root.Lang = "en-US"
        with pdf.open_outline() as outline:
            for i, (article, node) in enumerate(
                zip(doc.find_all("article"), outline.root, strict=True), start=1
            ):
                title = "Overview of errors" if i == 1 else article.h1.get_text()
                node.title = f"{i:02d}    {title}"
                node.destination = pdf.Root.Dests["/" + article["id"]]
                node.is_closed = True
        pdf.save(
            work / files[name],
            object_stream_mode=pikepdf.ObjectStreamMode.generate,
            compress_streams=True,
            linearize=True,
        )
        print(files[name], (work / files[name]).stat().st_size, "bytes")
