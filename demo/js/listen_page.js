/* Auralisation page: one looping <audio> per case; switching keeps the playback position (A/B). */
(function () {
  "use strict";
  var data = Demo.requireData();
  if (!data) return;
  var A = data.audio;
  if (!A) { document.getElementById("cases").textContent = "No audio: run python -m cabinsim.demo_export without --no-audio."; return; }
  var bands = A.bands_hz;
  var players = {}, selected = A.cases[0].key, playing = false;
  var baseline = A.cases[0];

  document.getElementById("calibration").textContent =
    "In these files a full-scale sine would be " + A.full_scale_sine_spl_db.toFixed(0) + " dB SPL.";

  // ---- one card per listening case
  var box = document.getElementById("cases");
  A.cases.forEach(function (c, k) {
    var audio = new Audio(c.file);
    audio.loop = true;
    audio.preload = "auto";
    players[c.key] = audio;
    var card = document.createElement("button");
    card.className = "card case";
    card.style.textAlign = "left";
    card.innerHTML = "<h2>" + c.label + "</h2>" +
      '<div class="stat"><div>SIL<b>' + c.sil_db.toFixed(1) + ' dB</b></div><div>dB(A)<b>' + c.dba.toFixed(1) +
      "</b></div><div>vs baseline<b>" + (k === 0 ? "–" : (c.dba - baseline.dba).toFixed(1) + " dB(A)") + "</b></div></div>";
    card.addEventListener("click", function () { select(c.key); });
    card.dataset.key = c.key;
    box.appendChild(card);
  });

  function select(key) {
    var previous = players[selected], next = players[key];
    if (key !== selected) {
      next.currentTime = previous.currentTime;
      if (playing) { next.play(); previous.pause(); }
      selected = key;
    }
    Array.prototype.forEach.call(box.children, function (card) { card.classList.toggle("active", card.dataset.key === key); });
    var c = A.cases.filter(function (x) { return x.key === key; })[0];
    document.getElementById("status").textContent = "Now: " + c.label;
    drawChart(c);
  }

  document.getElementById("play").addEventListener("click", function (e) {
    playing = !playing;
    if (playing) { players[selected].play(); e.target.textContent = "❚❚ Pause"; }
    else { players[selected].pause(); e.target.textContent = "▶ Play"; }
  });

  // ---- insertion-loss chart: baseline minus each solution, per band (positive = quieter)
  var chart = document.getElementById("chart"), ctx = chart.getContext("2d");
  var pad = { l: 56, r: 16, t: 16, b: 34 };
  // IL(f) = L_V0(f) - L_solution(f), both the model's 1/3-octave levels at the head
  var losses = {}, all = [0];
  A.cases.forEach(function (c) {
    if (c.key === baseline.key) return;
    losses[c.key] = c.spectrum_db.map(function (v, k) { return baseline.spectrum_db[k] - v; });
    all = all.concat(losses[c.key]);
  });
  var step = 2;                                                     // one fixed axis for every solution, so switching compares fairly
  var yMax = Math.ceil(Math.max.apply(null, all) / step) * step + step, yMin = Math.floor(Math.min.apply(null, all) / step) * step;
  var slot = (chart.width - pad.l - pad.r) / bands.length;
  function xc(k) { return pad.l + (k + 0.5) * slot; }
  function y(v) { return chart.height - pad.b - (v - yMin) / (yMax - yMin) * (chart.height - pad.t - pad.b); }
  function drawChart(c) {
    ctx.clearRect(0, 0, chart.width, chart.height);
    ctx.font = "12px system-ui, sans-serif"; ctx.fillStyle = Demo.INK2; ctx.lineWidth = 1;
    for (var v = yMin; v <= yMax; v += step) {
      ctx.strokeStyle = "#e1e0d9";
      ctx.beginPath(); ctx.moveTo(pad.l, y(v)); ctx.lineTo(chart.width - pad.r, y(v)); ctx.stroke();
      ctx.textAlign = "right"; ctx.fillText(v + " dB", pad.l - 6, y(v) + 4);
    }
    bands.forEach(function (b, k) {
      if ([63, 125, 250, 500, 1000, 2000, 4000].indexOf(b) < 0) return;
      ctx.textAlign = "center"; ctx.fillText(b >= 1000 ? b / 1000 + "k" : String(b), xc(k), chart.height - 12);
    });
    var values = losses[c.key];
    if (values) {
      ctx.font = "11px system-ui, sans-serif"; ctx.textAlign = "center";
      values.forEach(function (v, k) {
        var top = y(Math.max(v, 0)), bottom = y(Math.min(v, 0)), w = slot * 0.7;
        ctx.fillStyle = v >= 0 ? Demo.SERIES[0] : Demo.SERIES[1];
        ctx.fillRect(xc(k) - w / 2, top, w, Math.max(bottom - top, 1));
        ctx.fillStyle = Demo.INK2;
        ctx.fillText(v.toFixed(1), xc(k), v >= 0 ? top - 4 : bottom + 12);
      });
    } else {
      ctx.fillStyle = Demo.INK2; ctx.textAlign = "center"; ctx.font = "14px system-ui, sans-serif";
      ctx.fillText(baseline.label + " is the reference (0 dB in every band). Pick a solution to see its loss.",
                   (pad.l + chart.width - pad.r) / 2, (pad.t + chart.height - pad.b) / 2);
    }
    ctx.strokeStyle = "#8f8e86"; ctx.lineWidth = 1;                  // 0 dB = no change, drawn over the bars
    ctx.beginPath(); ctx.moveTo(pad.l, y(0)); ctx.lineTo(chart.width - pad.r, y(0)); ctx.stroke();
    document.getElementById("legend").innerHTML = values
      ? '<span style="--swatch:' + Demo.SERIES[0] + '">quieter than ' + baseline.label + '</span>' +
        '<span style="--swatch:' + Demo.SERIES[1] + '">louder than ' + baseline.label + '</span>'
      : "";
  }
  Demo.attachTooltip(chart, function (fx) {
    var k = Math.floor((fx * chart.width - pad.l) / slot);
    if (k < 0 || k >= bands.length) return null;
    var c = A.cases.filter(function (x) { return x.key === selected; })[0];
    var text = bands[k] + " Hz\n" + baseline.label + ": " + baseline.spectrum_db[k].toFixed(1) + " dB";
    if (losses[c.key]) text += "\n" + c.label + ": " + c.spectrum_db[k].toFixed(1) + " dB\nLoss: " + losses[c.key][k].toFixed(1) + " dB";
    return text;
  });

  select(selected);
})();
