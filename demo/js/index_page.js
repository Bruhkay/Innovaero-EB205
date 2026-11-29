/* Overview page: results table filled from demo_data.js (never hard-coded numbers). */
(function () {
  "use strict";
  var data = Demo.requireData();
  if (!data) return;
  var summary = data.summary, names = Object.keys(summary), baseline = summary[names[0]];
  var low = data.target_sil_db[0], high = data.target_sil_db[1];
  document.getElementById("target").textContent = low + "–" + high + " dB";

  function nc(value) { return typeof value === "string" ? value : "NC-" + value; }
  var html = "<tr><th>Variant</th><th>dB(A) seated</th><th>dB(A) reclined</th><th>Δ dB(A) vs V0</th>" +
    "<th>SIL seated</th><th>NC seated</th><th>RC seated</th><th>Added mass (kg/m²)</th><th>Report as submitted, dB(A)</th></tr>";
  names.forEach(function (name, k) {
    var s = summary[name];
    html += "<tr><td>" + s.label + "</td><td>" + s.seated_dba.toFixed(1) + "</td><td>" + s.reclined_dba.toFixed(1) +
      "</td><td>" + (k === 0 ? "–" : (s.seated_dba - baseline.seated_dba).toFixed(1)) + "</td><td>" +
      s.seated_sil_db.toFixed(1) + (s.seated_sil_db <= high ? " ✓" : "") + "</td><td>" + nc(s.seated_nc) + "</td><td>" +
      s.seated_rc + "(" + s.seated_rc_tag + ")</td><td>" + s.added_mass_kg_m2.toFixed(2) + "</td><td>" +
      s.submitted_seated_dba.toFixed(1) + "</td></tr>";
  });
  document.getElementById("results").innerHTML = html;
})();
