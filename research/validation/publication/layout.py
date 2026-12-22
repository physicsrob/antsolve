"""Common table policy, units, labels and document structure."""

import html
import math
from decimal import ROUND_HALF_UP
from decimal import Decimal as D
from pathlib import Path
from statistics import mean

from .version import rev

keys = ["nec2", "opennec", "default"]
headers = ["NEC-2", "OpenNEC", "Antsolve"]
CATALOG_PAGES = 27
BRIEF_PAGES = 8


def val(r, k):
    if not r[k + "_re"]:
        return None
    return (
        complex(float(r[k + "_re"]), float(r[k + "_im"])) if r[k + "_im"] else float(r[k + "_re"])
    )


def vs(row, cols=keys):
    return [val(row, k) for k in ["measured"] + cols]


def mae(rr, fs=keys, rms=False):
    def forcol(k):
        if any(val(a, k) is None for a in rr):
            return None
        err = [abs(val(a, k) - val(a, "measured")) for a in rr]
        return math.sqrt(mean(x * x for x in err)) if rms else mean(err)

    return [forcol(k) for k in fs]


def rnd(x, nd):
    return D(format(float(x), ".13g")).quantize(D("1").scaleb(-nd), rounding=ROUND_HALF_UP)


def render(x, nd=2, sign=False):
    if x is None:
        return "—"
    if isinstance(x, complex):
        return (
            render(x.real, nd)
            + " "
            + ("−" if rnd(x.imag, nd) < 0 else "+")
            + " j"
            + render(abs(x.imag), nd)
        )
    x = rnd(x, nd)
    return (("+" if sign and x > 0 else "") + f"{0 if x == 0 else x:.{nd}f}").replace("-", "−")


def disp(x, n):
    if isinstance(x, complex):
        return complex(rnd(x.real, n), rnd(x.imag, n))
    return float(rnd(x, n))


def anchor(label, url):
    return f'<a href="{html.escape(url, quote=True)}">{label}</a>'


def internal(label, pg):
    return anchor(label, f"#p{pg}")


def span(text, cls):
    return f'<span class="{cls}">{text}</span>'


def note(text):
    return f'<p class="note">{text}</p>' if text else ""


def para(text):
    return "<p>" + text + "</p>"


def sub(text):
    return f"<h3>{text}</h3>"


def series(name, nums, nd=2, *, errors=False, mark="", sign=False, prefix="", no_rank=False):
    # Values are displayed first. Rank the visible distances, not binary tie breakers.
    # C marks a material omission, L a lower bound, _ a comparable prediction.
    label = [name] if isinstance(name, str) else name
    mark = mark or "_" * (len(nums) if errors else len(nums) - 1)
    if len(mark) != len(nums) - int(not errors) or set(mark) - set("CL_"):
        raise ValueError(f"invalid comparison flags {mark!r} for {name}")
    reference = 0 if errors else disp(nums[0], nd)
    raw = nums if errors else nums[1:]
    vals = [None if x is None else disp(x, nd) for x in raw]
    distances = [
        None if v is None or tag != "_" else rnd(abs(v - reference), nd)
        for v, tag in zip(vals, mark)
    ]
    comp = [a for a in distances if a is not None]
    best = min(comp) if not no_rank and len(comp) >= 2 else None
    values = [(prefix + render(nums[0], nd, sign), "meas")] if not errors else []
    for d, x, t in zip(distances, raw, mark):
        txt = render(x, nd, sign)
        cl = (
            "missing"
            if x is None
            else "control"
            if t == "C"
            else "bound"
            if t == "L"
            else "win"
            if best is not None and d == best
            else ""
        )
        if t == "C" and x is not None:
            txt += "<sup>c</sup>"
        if t == "L" and x is not None:
            txt = "≥ " + txt
        if cl == "win":
            txt = "<b>" + txt + "</b>"
        values.append((txt, cl))
    return [(t, "lab" + (" l" if j == 0 else "")) for j, t in enumerate(label)] + values


def pred(name, r, nd=2, cols=keys, **opts):
    return series(name, vs(r, cols), nd, **opts)


def score(name, nums, nd=2, **opts):
    return series(name, nums, nd, errors=True, **opts)


def means(name, rr, nd=2, fs=keys, rms=False, **opts):
    return score(name, mae(rr, fs, rms), nd, **opts)


def info(*cells):
    return [(str(t), "l" if i == 0 else "") for i, t in enumerate(cells)]


def table(head, rr, cls=""):
    th = "".join(f'<th scope="col">{h}</th>' for h in head)
    body = ""
    for r in rr:
        assert len(head) == len(r), (head, r)
        body += "<tr>" + "".join(f'<td class="{c}">{s}</td>' for s, c in r) + "</tr>"
    return f'<table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{body}</tbody></table>'


def raw(head, rr, cls="", cols=headers):
    return table(([head] if isinstance(head, str) else head) + ["Measured"] + cols, rr, cls)


def scores(head, rr, cls="", cols=headers):
    return table(([head] if isinstance(head, str) else head) + cols, rr, cls)


def models(*ms):
    return (
        '<div class="models">'
        + "".join(f"<div><strong>{k}</strong><p>{v}</p></div>" for k, v in ms)
        + "</div>"
    )


def both(old, new):
    return models(("NEC-2 / OpenNEC", old), ("Antsolve", new))


def three(nec, one, neo):
    return models(*zip(headers, [nec, one, neo]))


def article(i, category, title, main, src, classes="", count=CATALOG_PAGES):
    label = (
        f"Experiment {i - 1:02} &nbsp; / &nbsp; {category}"
        if 2 <= i <= 20 and count == CATALOG_PAGES
        else category
    )
    brand = "NEC<span>-Neo</span>"
    if i > 1:
        brand = internal(brand, 1)
    return f'''<article id="p{i}" class="{classes}">
 <header><div>{brand}</div><small>{label}</small><b>{i:02} / {count:02}</b></header>
 <main><h1>{title}</h1>{main}</main>
 <footer><div>{src}</div><div>{internal("Overview", 1) if i != 1 else "Antsolve"} &nbsp;·&nbsp; {rev}</div></footer></article>'''


def exp(i, category, title, setup, solver, results, src, cls=""):
    def head(word):
        return f"<h2>{word}</h2>"

    s = (
        head("Experimental setup")
        + setup
        + head("Solver models")
        + solver
        + head("Measurements and predictions")
        + results
    )
    return article(i, category, title, s, src, "experiment " + cls)


def export(out, pages, title, name):
    css = (Path(__file__).parent / "styles.css").read_text()
    (out / (name + ".html")).write_text(
        '<!DOCTYPE html><html lang="en-US"><head><meta charset="utf-8"><title>'
        + title
        + " | Antsolve</title><style>"
        + css
        + "</style></head><body>"
        + "".join(pages)
        + "</body></html>"
    )
