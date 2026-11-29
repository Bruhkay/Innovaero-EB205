/* Navigation bar shared by the demo pages; marks the current page as active. */
(function () {
  "use strict";
  var pages = [["index.html", "Overview"], ["listen.html", "Listen"]];
  var here = location.pathname.split("/").pop() || "index.html";
  var nav = document.querySelector("header.top nav");
  if (!nav) return;
  nav.innerHTML = pages.map(function (p) {
    return '<a href="' + p[0] + '"' + (p[0] === here ? ' class="active"' : "") + ">" + p[1] + "</a>";
  }).join("");
})();
