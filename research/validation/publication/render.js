// Typeset the local report and check the printed layout before writing a PDF.
const { chromium } = require(process.env.NODE_DRIVER || "playwright");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");

async function measure() {
  await document.fonts.ready;
  for (const image of document.images) {
    if (!image.complete || !image.naturalWidth || !image.alt) throw Error("Missing figure");
  }
  for (const a of document.links) {
    if (!a.href.startsWith("https://") && !document.getElementById(a.hash.slice(1))) {
      throw Error("Invalid hyperlink " + a.href);
    }
  }

  const bugs = [], layout = [];
  const bounds = (node) => node.getBoundingClientRect();
  const elements = [
    "main table", "main td", "main th", "main figure", "main img", "main h1", "main p",
    "main svg", "main a", "main code", "footer>div", "main svg text"
  ].join(",");
  for (const page of document.querySelectorAll("article")) {
    const box = (selector) => bounds(page.querySelector(selector));
    const body = box("main");
    const gap = 0.75 * (box("footer").top - body.bottom);
    for (const item of page.querySelectorAll(elements)) {
      const r = bounds(item);
      const svg = item.closest("svg");
      const area = svg ? bounds(svg) : body;
      if (r.left < area.left - 1 || r.right > area.right + 1 ||
          item.scrollWidth - item.clientWidth > 1 ||
          (svg && (r.top < area.top || r.bottom > area.bottom + 1))) {
        bugs.push([page.id, item.tagName, item.textContent.slice(0, 48)]);
      }
    }
    for (const svg of page.querySelectorAll("svg")) {
      const labels = [...svg.querySelectorAll("text")];
      labels.forEach((a, i) => {
        for (const b of labels.slice(i + 1)) {
          const x = bounds(a), y = bounds(b);
          if (Math.min(x.right, y.right) - Math.max(x.left, y.left) > 2 &&
              Math.min(x.bottom, y.bottom) - Math.max(x.top, y.top) > 2.5) {
            bugs.push([page.id, "labels", a.textContent, b.textContent]);
          }
        }
      });
    }
    if (box("footer").bottom - bounds(page).top > 1040 || box("footer>div").height > 38) {
      bugs.push([page.id, "footer"]);
    }
    if (gap < 10) bugs.push([page.id, "clearance", gap]);
    layout.push({page: page.id, gap: Math.round(gap), title: Math.round(box("h1").height * 0.75)});
  }
  return {layout, bugs};
}

async function render(dir, name) {
  const file = (ext) => path.join(dir, name + ext);
  const browser = await chromium.launch({executablePath: process.env.CHROME_DEV, headless: true});
  try {
    const page = await browser.newPage({viewport: {width: 816, height: 1056}, offline: true});
    await page.emulateMedia({media: "print"});
    await page.goto(pathToFileURL(file(".html")).href);
    const result = await page.evaluate(measure);
    fs.writeFileSync(file(".layout.json"), JSON.stringify(result));
    if (result.bugs.length) throw Error("Layout problems " + JSON.stringify(result.bugs));
    await page.pdf({
      path: file(".raw.pdf"), preferCSSPageSize: true, printBackground: true,
      tagged: true, outline: true, displayHeaderFooter: false
    });
  } finally {
    await browser.close();
  }
}

render(process.argv[2], process.argv[3]).catch((error) => {
  console.error(error);
  process.exitCode = 1;
});
