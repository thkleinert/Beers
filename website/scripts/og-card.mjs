// Renders public/og.png, the 1200x630 preview card that links to the site show
// (og:image in src/layouts/Base.astro). Not part of the build: run it by hand after
// changing the logo or the text below, and commit the PNG.
//   node scripts/og-card.mjs
// Uses sharp, which Astro installs; the text falls back to the system sans-serif.
import { readFile } from "node:fs/promises";
import { join } from "node:path";
import { fileURLToPath } from "node:url";
import sharp from "sharp";

const site = join(fileURLToPath(import.meta.url), "..", "..");
const logo = await readFile(join(site, "public", "logo-dark.svg"), "utf8");
const logoBody = logo.replace(/^[\s\S]*?<svg[^>]*>/, "").replace(/<\/svg>\s*$/, "");

const font = "Helvetica Neue, Helvetica, Arial, sans-serif";
const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="630" viewBox="0 0 1200 630">
  <rect width="1200" height="630" fill="#130F0C"/>
  <rect x="0" y="0" width="1200" height="10" fill="#E09A12"/>
  <g transform="translate(96 120) scale(6.4)">${logoBody}</g>
  <text x="100" y="368" font-family="${font}" font-size="46" font-weight="600" fill="#F3EADB">Bilevel Exact and Extensible Research Solver</text>
  <text x="100" y="428" font-family="${font}" font-size="30" fill="#B4A390">Complementarity branch-and-bound for linear bilevel problems.</text>
  <text x="100" y="470" font-family="${font}" font-size="30" fill="#B4A390">No big-M. Open source, built on HiGHS.</text>
  <text x="100" y="560" font-family="${font}" font-size="30" font-weight="600" fill="#F2B033">beers-solver.com</text>
</svg>`;

await sharp(Buffer.from(svg)).png({ compressionLevel: 9 }).toFile(join(site, "public", "og.png"));
console.log("og-card: wrote public/og.png");
