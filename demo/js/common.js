/* Shared helpers for the demo pages: data check, tooltip, colours. */
(function (root) {
  "use strict";
  var INK = "#0b0b0b", INK2 = "#52514e", SURFACE = "#fcfcfb";

  // Tooltip that follows the pointer over an element; `text(x, y)` returns the content or null.
  function attachTooltip(element, text) {
    var tip = document.createElement("div");
    tip.className = "tooltip";
    tip.hidden = true;
    document.body.appendChild(tip);
    element.addEventListener("pointermove", function (e) {
      var rect = element.getBoundingClientRect();
      var content = text((e.clientX - rect.left) / rect.width, (e.clientY - rect.top) / rect.height);
      if (content === null) { tip.hidden = true; return; }
      tip.textContent = content;
      tip.hidden = false;
      tip.style.left = (e.pageX + 14) + "px";
      tip.style.top = (e.pageY + 14) + "px";
    });
    element.addEventListener("pointerleave", function () { tip.hidden = true; });
  }

  function requireData() {
    if (!root.CABINSIM_DATA) {
      document.body.insertAdjacentHTML("afterbegin",
        '<p class="missing">demo/data/demo_data.js not found. Run <code>python -m cabinsim.demo_export</code> first.</p>');
      return null;
    }
    return root.CABINSIM_DATA;
  }

  root.Demo = {
    attachTooltip: attachTooltip, requireData: requireData,
    INK: INK, INK2: INK2, SURFACE: SURFACE,
    SERIES: ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
  };
})(this);
