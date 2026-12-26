// Site chrome: theme toggle (Lager / Stout) and the "On the menu" dropdown.
export function initChrome() {
  const root = document.documentElement;
  const themeBtns = document.querySelectorAll(".theme button");
  const dark = matchMedia("(prefers-color-scheme: dark)");
  const current = () => root.getAttribute("data-theme") || (dark.matches ? "dark" : "light");
  const sync = () => themeBtns.forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.t === current())));
  themeBtns.forEach((b) =>
    b.addEventListener("click", () => {
      root.setAttribute("data-theme", b.dataset.t);
      try { localStorage.setItem("beers-theme", b.dataset.t); } catch (e) {}
      sync();
    }),
  );
  dark.addEventListener("change", sync);
  sync();

  const panel = document.getElementById("menupanel");
  const btn = document.getElementById("menubtn");
  let closeT = null, openedAt = 0;
  const open = () => {
    clearTimeout(closeT);
    if (panel.hidden) openedAt = Date.now();
    panel.hidden = false;
    btn.setAttribute("aria-expanded", "true");
  };
  const close = () => {
    clearTimeout(closeT);
    panel.hidden = true;
    btn.setAttribute("aria-expanded", "false");
  };
  // A hover opens it on mouse devices; a click right after that hover keeps it open.
  btn.addEventListener("click", () => (panel.hidden || Date.now() - openedAt < 600 ? open() : close()));
  if (matchMedia("(hover: hover) and (pointer: fine)").matches) {
    for (const n of [btn, panel]) {
      n.addEventListener("mouseenter", open);
      n.addEventListener("mouseleave", () => { closeT = setTimeout(close, 220); });
    }
  }
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && !panel.hidden) { close(); btn.focus(); }
  });
  // Tabbing out of the open panel closes it, as an outside click does. The panel
  // follows the button in the document, so Tab from the button enters it.
  panel.addEventListener("focusout", (e) => {
    if (!panel.hidden && !panel.contains(e.relatedTarget) && !btn.contains(e.relatedTarget)) close();
  });
  document.addEventListener("click", (e) => {
    if (!panel.hidden && !panel.contains(e.target) && !btn.contains(e.target)) close();
  });

  // A table or formula wider than its box scrolls sideways: fade the edge that hides
  // more, and let the keyboard reach it.
  const scrollers = [...document.querySelectorAll(".tablewrap, .math, .code.out, .tools .groups")];
  const mark = (s) => {
    const more = s.scrollWidth - s.clientWidth > 2;
    s.classList.toggle("more-right", more && s.scrollLeft + s.clientWidth < s.scrollWidth - 2);
    // A row of buttons is reached through its buttons; a table or a block is not.
    if (s.matches(".groups")) return;
    if (more) {
      s.tabIndex = 0;
      s.setAttribute("role", "region");
      if (!s.hasAttribute("aria-label")) {
        s.setAttribute("aria-label", (s.dataset.label || s.querySelector("caption")?.textContent || "Table") + ", scrolls sideways");
        s.dataset.labelled = "";
      }
    } else if (s.getAttribute("role") === "region") {
      s.removeAttribute("tabindex");
      s.removeAttribute("role");
      if ("labelled" in s.dataset) { s.removeAttribute("aria-label"); delete s.dataset.labelled; }
    }
  };
  if (scrollers.length) {
    // The content is watched too, since a table filled in later changes its width.
    const ro = new ResizeObserver((es) => es.forEach((e) => mark(scrollers.includes(e.target) ? e.target : e.target.parentElement)));
    for (const s of scrollers) {
      ro.observe(s);
      if (s.firstElementChild) ro.observe(s.firstElementChild);
      s.addEventListener("scroll", () => mark(s), { passive: true });
    }
  }

  for (const b of document.querySelectorAll(".copy")) {
    b.addEventListener("click", () => {
      const done = (t) => { b.textContent = t; setTimeout(() => (b.textContent = "Copy"), 1400); };
      navigator.clipboard?.writeText(b.dataset.copy).then(() => done("Copied"), () => done("Copy failed"));
    });
  }
}
