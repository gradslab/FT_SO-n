// Project page behaviour: theme, scroll effects, synced comparison videos, butterfly bars,
// figure lightbox, and the interactive one-axis chart demo.
(function () {
  'use strict';
  var root = document.documentElement;
  var reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  // ---------------------------------------------------------------- theme (dark default)
  var tbtn = document.getElementById('theme');
  function setTheme(v) {
    if (v === 'light') root.setAttribute('data-theme', 'light'); else root.removeAttribute('data-theme');
    if (tbtn) tbtn.querySelector('span').textContent = v === 'light' ? 'Light' : 'Dark';
    try { localStorage.setItem('ftson-theme', v); } catch (e) {}
    if (window.__demoRedraw) window.__demoRedraw();
  }
  var saved = 'dark';
  try { saved = localStorage.getItem('ftson-theme') || 'dark'; } catch (e) {}
  setTheme(saved);
  if (tbtn) tbtn.addEventListener('click', function () {
    setTheme(root.getAttribute('data-theme') === 'light' ? 'dark' : 'light');
  });

  // ---------------------------------------------------------------- top bar + scrollspy
  var bar = document.querySelector('.topbar');
  window.addEventListener('scroll', function () { bar.classList.toggle('scrolled', window.scrollY > 40); }, { passive: true });
  var links = [].slice.call(document.querySelectorAll('.topbar nav a'));
  if ('IntersectionObserver' in window) {
    var spy = new IntersectionObserver(function (es) {
      es.forEach(function (e) {
        if (e.isIntersecting) links.forEach(function (a) { a.classList.toggle('on', a.getAttribute('href') === '#' + e.target.id); });
      });
    }, { rootMargin: '-45% 0px -50% 0px' });
    links.forEach(function (a) { var t = document.querySelector(a.getAttribute('href')); if (t) spy.observe(t); });
  }

  // ---------------------------------------------------------------- reveal + bar fill
  function fillBars(scope) {
    [].forEach.call(scope.querySelectorAll('.bar'), function (b) {
      var w = b.getAttribute('data-w') + '%';
      b.style.setProperty('--w', w); b.querySelector('i').style.width = w;
    });
  }
  var blocks = document.querySelectorAll('.reveal');
  if (reduce || !('IntersectionObserver' in window)) {
    [].forEach.call(blocks, function (b) { b.classList.add('in'); fillBars(b); });
  } else {
    var ro = new IntersectionObserver(function (es) {
      es.forEach(function (e) {
        if (e.isIntersecting) { e.target.classList.add('in'); fillBars(e.target); ro.unobserve(e.target); }
      });
    }, { rootMargin: '0px 0px -10% 0px', threshold: 0.05 });
    [].forEach.call(blocks, function (b) { ro.observe(b); });
  }

  // ---------------------------------------------------------------- lightbox
  var lb = document.createElement('div'); lb.className = 'lightbox'; lb.innerHTML = '<img alt="">';
  document.body.appendChild(lb);
  lb.addEventListener('click', function () { lb.classList.remove('on'); });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape') lb.classList.remove('on'); });
  [].forEach.call(document.querySelectorAll('.fig img'), function (im) {
    im.addEventListener('click', function () { lb.querySelector('img').src = im.src; lb.classList.add('on'); });
  });

  // ---------------------------------------------------------------- copy buttons
  [].forEach.call(document.querySelectorAll('pre'), function (pre) {
    var b = document.createElement('button'); b.className = 'copy'; b.type = 'button'; b.textContent = 'Copy';
    b.addEventListener('click', function () {
      var txt = pre.querySelector('code').innerText;
      (navigator.clipboard ? navigator.clipboard.writeText(txt) : Promise.reject()).then(function () {
        b.textContent = 'Copied'; setTimeout(function () { b.textContent = 'Copy'; }, 1400);
      }, function () {});
    });
    pre.appendChild(b);
  });

  // ---------------------------------------------------------------- head-to-head: synced videos
  var vs = document.getElementById('versusbox');
  if (vs) {
    var L = document.getElementById('vL'), R = document.getElementById('vR');
    var scrub = document.getElementById('scrub'), tlab = document.getElementById('tlab'), pbtn = document.getElementById('vplay');
    var rlab = document.getElementById('rlab');
    var data = JSON.parse(vs.getAttribute('data-baselines'));
    function syncR() { if (Math.abs(R.currentTime - L.currentTime) > 0.12) R.currentTime = L.currentTime; }
    L.addEventListener('timeupdate', function () {
      syncR();
      if (L.duration) { scrub.value = 1000 * L.currentTime / L.duration; }
      tlab.textContent = L.currentTime.toFixed(1) + ' / ' + (L.duration || 0).toFixed(1) + ' s';
    });
    L.addEventListener('play', function () { R.play(); pbtn.textContent = 'Pause'; });
    L.addEventListener('pause', function () { R.pause(); pbtn.textContent = 'Play'; });
    pbtn.addEventListener('click', function () { if (L.paused) L.play(); else L.pause(); });
    scrub.addEventListener('input', function () {
      if (!L.duration) return;
      L.currentTime = R.currentTime = scrub.value / 1000 * L.duration;
    });
    function pick(key) {
      var d = data[key];
      [].forEach.call(document.querySelectorAll('#bsel button'), function (b) { b.classList.toggle('on', b.getAttribute('data-k') === key); });
      var t = L.currentTime, playing = !L.paused;
      R.src = d.video; R.poster = d.poster; rlab.textContent = d.label;
      R.addEventListener('loadedmetadata', function once() { R.removeEventListener('loadedmetadata', once); R.currentTime = t; if (playing) R.play(); });
      document.getElementById('butterfly').style.setProperty('--bc', d.color);
      document.getElementById('bfname').textContent = d.short;
      [].forEach.call(document.querySelectorAll('#butterfly .bf-row'), function (row) {
        var m = row.getAttribute('data-m'), v = d.metrics[m];
        var pr = row.querySelector('.bar.l'), br = row.querySelector('.bar.r');
        var mx = Math.max(v.p, v.b);
        pr.setAttribute('data-w', (78 * v.p / mx).toFixed(1)); br.setAttribute('data-w', (78 * v.b / mx).toFixed(1));
        pr.querySelector('span').textContent = v.pt; br.querySelector('span').textContent = v.bt;
      });
      document.getElementById('verdict').innerHTML = d.verdict;
      var bf = document.getElementById('butterfly'); if (bf.classList.contains('in')) fillBars(bf);
    }
    [].forEach.call(document.querySelectorAll('#bsel button'), function (b) {
      b.addEventListener('click', function () { pick(b.getAttribute('data-k')); });
    });
    pick('zou');
  }

  // ---------------------------------------------------------------- interactive chart demo
  // One-axis rotation, theta in (-pi, pi). A chart xi = H(theta) turns theta'' = u into xi'' = v, and the
  // paper's Euclidean law v(xi, xi') is applied in the chart. The logarithmic chart (xi = theta) has image
  // (-pi, pi); the radial charts xi = x (1 + x^2)^((gamma - 1) / 2), x = 2 tan(theta / 2), have image R.
  var demo = document.getElementById('demo');
  if (!demo) return;
  function sp(x, p) { return (x < 0 ? -1 : 1) * Math.pow(Math.abs(x), p); }
  function aa(p) { return p / (2 - p); }
  var LAWS = {
    linear: function (x, y) { return -2 * x - 2.5 * y; },
    FT: function (x, y) { return -2 * sp(x, aa(0.65)) - 2.5 * sp(y, 0.65); },
    FxT: function (x, y) { return -2 * sp(x, aa(0.65)) - 2.5 * sp(y, 0.65) - 0.8 * sp(x, aa(1.35)) - 0.8 * sp(y, 1.35); }
  };
  function Hr(th, g) { var x = 2 * Math.tan(th / 2); return x * Math.pow(1 + x * x, (g - 1) / 2); }
  function dHr(th, g) { var x = 2 * Math.tan(th / 2), A = 1 + x * x; return Math.pow(A, (g - 1) / 2) * (1 + g * x * x) / A * (1 + x * x / 4); }
  function Hinv(xi, g) { // monotone in x: bisection on x, then theta = 2 atan(x / 2)
    var lo = -1e8, hi = 1e8, f = function (x) { return x * Math.pow(1 + x * x, (g - 1) / 2) - xi; };
    if (g === 1) return 2 * Math.atan(xi / 2);
    for (var i = 0; i < 200; i++) { var m = 0.5 * (lo + hi); if (f(m) > 0) hi = m; else lo = m; }
    return 2 * Math.atan(0.5 * (lo + hi) / 2);
  }
  var S = { law: 'FxT', th0: 150, w0: 5, g: 1, t: 0, playing: false, trL: null, trR: null };
  var DT = 5e-4, TMAX = 8;
  function simulate(chart) {
    var law = LAWS[S.law], th = S.th0 * Math.PI / 180, w = S.w0, xi, eta;
    if (chart === 'log') { xi = th; eta = w; } else { xi = Hr(th, S.g); eta = dHr(th, S.g) * w; }
    var out = [], t = 0, exit = null, settle = null;
    var f = function (s) { return [s[1], law(s[0], s[1])]; };
    for (var k = 0; t <= TMAX + 1e-9; k++) {
      var thp = chart === 'log' ? xi : Hinv(xi, S.g);
      if (k % 20 === 0) out.push([t, xi, thp]);
      if (chart === 'log' && Math.abs(xi) >= Math.PI && exit === null) { exit = t; out.push([t, xi, thp]); break; }
      if (settle === null && Math.abs(thp) < 1e-3 && Math.abs(eta) < 1e-3) settle = t;
      var s = [xi, eta], k1 = f(s), k2 = f([s[0] + DT / 2 * k1[0], s[1] + DT / 2 * k1[1]]);
      var k3 = f([s[0] + DT / 2 * k2[0], s[1] + DT / 2 * k2[1]]), k4 = f([s[0] + DT * k3[0], s[1] + DT * k3[1]]);
      xi += DT / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); eta += DT / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]);
      t += DT;
    }
    return { pts: out, exit: exit, settle: settle };
  }
  function css(v) { return getComputedStyle(root).getPropertyValue(v).trim(); }
  function sample(tr, t) {
    var p = tr.pts, i = Math.min(p.length - 1, Math.floor(t / (20 * DT)));
    return p[Math.max(0, i)];
  }
  function draw(canvas, tr, chart) {
    var dpr = window.devicePixelRatio || 1, W = canvas.clientWidth, H = W * 0.92;
    canvas.width = W * dpr; canvas.height = H * dpr; canvas.style.height = H + 'px';
    var c = canvas.getContext('2d'); c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, W, H);
    var ink = css('--ink'), mut = css('--muted'), line = css('--line-2'), bad = css('--bad'), acc = chart === 'log' ? css('--p2') : css('--p1');
    var tEnd = tr.exit !== null ? tr.exit : TMAX, t = Math.min(S.t, tEnd), cur = sample(tr, t);
    // dial
    var cx = W / 2, cy = H * 0.30, r = H * 0.22;
    c.lineWidth = 2; c.strokeStyle = line; c.beginPath(); c.arc(cx, cy, r, 0, 2 * Math.PI); c.stroke();
    for (var k = 0; k < 12; k++) { var a = k * Math.PI / 6; c.beginPath(); c.moveTo(cx + Math.sin(a) * r * 0.9, cy - Math.cos(a) * r * 0.9); c.lineTo(cx + Math.sin(a) * r, cy - Math.cos(a) * r); c.stroke(); }
    c.fillStyle = css('--ok'); c.beginPath(); c.arc(cx, cy - r, 5, 0, 7); c.fill();
    c.fillStyle = bad; c.beginPath(); c.arc(cx, cy + r, 6, 0, 7); c.fill();
    c.font = '12px Inter, sans-serif'; c.textAlign = 'center'; c.fillStyle = mut;
    c.fillText('goal  θ = 0', cx, cy - r - 12); c.fillText('θ = ±180°', cx, cy + r + 20);
    var th = cur[2], exited = tr.exit !== null && S.t >= tr.exit;
    c.strokeStyle = exited ? bad : acc; c.lineWidth = 5; c.lineCap = 'round';
    c.beginPath(); c.moveTo(cx, cy); c.lineTo(cx + Math.sin(th) * r * 0.82, cy - Math.cos(th) * r * 0.82); c.stroke();
    c.fillStyle = ink; c.beginPath(); c.arc(cx, cy, 5, 0, 7); c.fill();
    // chart-coordinate plot
    var px = 46, py = H * 0.60, pw = W - px - 14, ph = H * 0.34;
    var ymax = 4;
    tr.pts.forEach(function (p) { ymax = Math.max(ymax, Math.abs(p[1]) * 1.12); });
    ymax = Math.min(ymax, 60);
    function X(tt) { return px + pw * tt / TMAX; }
    function Y(v) { return py + ph / 2 - (ph / 2) * Math.max(-1, Math.min(1, v / ymax)); }
    if (chart === 'log') {
      c.fillStyle = css('--surface-2'); c.fillRect(px, Y(Math.PI), pw, Y(-Math.PI) - Y(Math.PI));
      c.strokeStyle = bad; c.setLineDash([5, 4]); c.lineWidth = 1.2;
      [Math.PI, -Math.PI].forEach(function (v) { c.beginPath(); c.moveTo(px, Y(v)); c.lineTo(px + pw, Y(v)); c.stroke(); });
      c.setLineDash([]); c.fillStyle = bad; c.textAlign = 'right'; c.fillText('chart image ends at |ξ| = π', px + pw - 4, Y(Math.PI) - 6);
    } else {
      c.fillStyle = css('--surface-2'); c.fillRect(px, py, pw, ph);
      c.fillStyle = mut; c.textAlign = 'right'; c.fillText('chart image is all of ℝ', px + pw - 4, py + 14);
    }
    c.strokeStyle = line; c.lineWidth = 1; c.beginPath(); c.moveTo(px, Y(0)); c.lineTo(px + pw, Y(0)); c.stroke();
    c.beginPath(); c.moveTo(px, py); c.lineTo(px, py + ph); c.stroke();
    c.fillStyle = mut; c.textAlign = 'right'; c.fillText(ymax.toFixed(0), px - 6, py + 10); c.fillText('-' + ymax.toFixed(0), px - 6, py + ph);
    c.textAlign = 'center'; c.fillText('t [s]', px + pw / 2, py + ph + 16); c.save(); c.translate(14, py + ph / 2); c.rotate(-Math.PI / 2); c.fillText('chart coordinate ξ', 0, 0); c.restore();
    c.strokeStyle = acc; c.lineWidth = 2.2; c.beginPath();
    tr.pts.forEach(function (p, i) { if (p[0] > t) return; if (i === 0) c.moveTo(X(p[0]), Y(p[1])); else c.lineTo(X(p[0]), Y(p[1])); });
    c.stroke();
    if (exited) { c.fillStyle = bad; c.beginPath(); c.arc(X(tr.exit), Y(cur[1]), 6, 0, 7); c.fill(); }
  }
  var cL = document.getElementById('cvL'), cR = document.getElementById('cvR');
  var stL = document.getElementById('stL'), stR = document.getElementById('stR');
  function status() {
    var e = S.trL.exit;
    if (e !== null && S.t >= e) { stL.className = 'status bad'; stL.textContent = 'Left the chart at t = ' + e.toFixed(2) + ' s: the attitude law is no longer defined'; }
    else if (S.trL.settle !== null && S.t >= S.trL.settle) { stL.className = 'status good'; stL.textContent = 'Settled at t = ' + S.trL.settle.toFixed(2) + ' s'; }
    else { stL.className = 'status'; stL.textContent = e !== null ? 'Heading for the chart boundary…' : 'Converging…'; }
    var s = S.trR.settle;
    if (s !== null && S.t >= s) { stR.className = 'status good'; stR.textContent = 'Settled at t = ' + s.toFixed(2) + ' s, never left the chart'; }
    else { stR.className = 'status'; stR.textContent = 'Converging…'; }
  }
  function redraw() { draw(cL, S.trL, 'log'); draw(cR, S.trR, 'cayley'); status(); }
  window.__demoRedraw = function () { if (S.trL) redraw(); };
  function reset() { S.trL = simulate('log'); S.trR = simulate('radial'); S.t = 0; redraw(); }
  var last = 0;
  function loop(ts) {
    if (!S.playing) return;
    var dt = last ? Math.min(0.05, (ts - last) / 1000) : 0; last = ts;
    S.t += dt * 0.6;                       // 0.6 x real time
    if (S.t > TMAX) { S.t = TMAX; S.playing = false; document.getElementById('dplay').textContent = 'Replay'; }
    redraw();
    if (S.playing) requestAnimationFrame(loop);
  }
  function play() {
    if (S.t >= TMAX) S.t = 0;
    S.playing = true; last = 0; document.getElementById('dplay').textContent = 'Pause'; requestAnimationFrame(loop);
  }
  document.getElementById('dplay').addEventListener('click', function () {
    if (S.playing) { S.playing = false; this.textContent = 'Play'; } else play();
  });
  function bind(id, key, fmt) {
    var el = document.getElementById(id), out = document.getElementById(id + 'v');
    el.addEventListener('input', function () { S[key] = parseFloat(el.value); out.textContent = fmt(S[key]); S.playing = false; document.getElementById('dplay').textContent = 'Play'; reset(); });
    out.textContent = fmt(S[key]);
  }
  bind('th0', 'th0', function (v) { return v.toFixed(0) + '°'; });
  bind('w0', 'w0', function (v) { return v.toFixed(1) + ' rad/s'; });
  bind('gam', 'g', function (v) { return v.toFixed(2) + (Math.abs(v - 1) < 1e-9 ? ' (Cayley)' : ''); });
  [].forEach.call(document.querySelectorAll('#lawsel button'), function (b) {
    b.addEventListener('click', function () {
      S.law = b.getAttribute('data-k');
      [].forEach.call(document.querySelectorAll('#lawsel button'), function (x) { x.classList.toggle('on', x === b); });
      S.playing = false; document.getElementById('dplay').textContent = 'Play'; reset();
    });
  });
  window.addEventListener('resize', function () { if (S.trL) redraw(); });
  reset();
  if ('IntersectionObserver' in window && !reduce) {
    var once = new IntersectionObserver(function (es) {
      if (es[0].isIntersecting) { play(); once.disconnect(); }
    }, { threshold: 0.5 });
    once.observe(demo);
  }
})();
