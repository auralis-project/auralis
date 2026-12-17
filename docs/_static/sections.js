// Open the section containing a linked heading or command.
function showSection() {
  const id = location.hash.slice(1);
  if (!id) return;
  const target = document.getElementById(id);
  if (!target) return;
  const parent = target.closest("details") ||
    (target.matches("h2") && target.nextElementSibling?.closest("details"));
  if (parent) {
    parent.open = true;
    target.scrollIntoView();
  }
}

window.addEventListener("hashchange", showSection);
window.addEventListener("DOMContentLoaded", showSection);
