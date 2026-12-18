// The theme of the page: light by default, dark when the switch is on. The choice is kept
// in localStorage. This file runs in <head>, before the style sheet, so that a dark page
// does not show light for a moment when it loads.
(function () {
  var KEY = "exactcounts-theme";
  var root = document.documentElement;
  function stored() {
    try {
      return localStorage.getItem(KEY);
    } catch (e) {
      return null;
    }
  }
  function apply(theme) {
    if (theme === "dark") root.setAttribute("data-theme", "dark");
    else root.removeAttribute("data-theme");
    var sw = document.getElementById("theme-switch");
    if (sw) sw.setAttribute("aria-checked", theme === "dark" ? "true" : "false");
  }
  apply(stored());
  document.addEventListener("DOMContentLoaded", function () {
    var sw = document.getElementById("theme-switch");
    if (!sw) return;
    apply(stored());
    sw.addEventListener("click", function () {
      var theme = root.getAttribute("data-theme") === "dark" ? "light" : "dark";
      try {
        localStorage.setItem(KEY, theme);
      } catch (e) {
        /* private mode: the switch still works for this page */
      }
      apply(theme);
    });
  });
})();
