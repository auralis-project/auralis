// Follow bookmarks to studies that moved to separate pages.
function followStudy(id) {
  if (document.getElementById("validation-against-bras")) {
    const sections = [
      "reflection-from-a-plane-rs1",
      "rooms-cr-scenes",
      "scenes-with-one-object-rs-scenes",
      "the-top-octave",
    ];
    if (sections.includes(id)) location.replace("bras-results.html" + location.hash);
    return;
  }

  const reports = document.getElementById("experimental-wave-and-rendering-options")
    ?.closest("article");
  if (!reports) return;

  // Sphinx numbered the repeated "Measured rooms" headings.
  if (id === "id1" || id === "id2") {
    const rooms = reports.querySelectorAll('a[href$="#measured-rooms"]');
    const link = rooms[Number(id.slice(2))];
    if (link) location.replace(link.href);
    return;
  }
  for (const link of reports.querySelectorAll(".toctree-wrapper a")) {
    if (link.hash === location.hash || link.pathname.endsWith("/" + id + ".html")) {
      location.replace(link.href);
      return;
    }
  }
}

// Open collapsed examples and signatures when following a link.
function showSection() {
  const id = location.hash.slice(1);
  if (!id) return;
  const target = document.getElementById(id);
  if (!target) {
    followStudy(id);
    return;
  }
  const parent = target.closest("details") ||
    (target.matches("h2") && target.nextElementSibling?.closest("details"));
  if (parent) {
    parent.open = true;
    target.scrollIntoView();
  }
}

window.addEventListener("hashchange", showSection);
window.addEventListener("DOMContentLoaded", showSection);
