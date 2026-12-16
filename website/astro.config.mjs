import { defineConfig } from "astro/config";
import externalLinks from "./integrations/external-links.mjs";

// Static site; Cloudflare Pages serves `dist/`. `site` makes canonical URLs, the
// sitemap and robots.txt absolute.
export default defineConfig({
  site: "https://beers-solver.com",
  output: "static",
  trailingSlash: "ignore",
  build: { format: "directory" },
  integrations: [externalLinks()],
});
