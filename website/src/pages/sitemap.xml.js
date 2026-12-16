// /sitemap.xml: every page of the site, for search engines. Built from the files in
// src/pages/, so a new page is listed without touching this file; the 404 page and
// the data downloads of Brewing history are left out.
const files = Object.keys(import.meta.glob("./*.astro"));

export function GET({ site }) {
  const paths = files
    .map((f) => f.slice(2, -".astro".length))
    .filter((name) => name !== "404")
    .map((name) => (name === "index" ? "/" : `/${name}/`))
    .sort();
  const urls = paths.map((p) => `  <url><loc>${new URL(p, site)}</loc></url>`);
  const xml = [
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
    ...urls,
    "</urlset>",
    "",
  ].join("\n");
  return new Response(xml, { headers: { "Content-Type": "application/xml; charset=utf-8" } });
}
