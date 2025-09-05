const canvas = document.getElementById('canvas');
const ctx = canvas.getContext('2d', { alpha: false });


/** @type {{x:number,y:number,src?:'pixel'|'geo'}[]} */
let points = [];
let hull = [];


const epsInput = document.getElementById('epsilon');
const realtimeInput = document.getElementById('realtime');
const noiseInput = document.getElementById('noise');
const numPointsInput = document.getElementById('num-points');


document.getElementById('btn-generate').addEventListener('click', () => {
  const n = clamp(+numPointsInput.value || 50, 3, 5000);
  const sigma = +noiseInput.value || 0;
  points = genRandomPoints(n, sigma);
  autoCompute();
});


document.getElementById('btn-compute').addEventListener('click', () => {
  computeHull();
});


document.getElementById('btn-clear').addEventListener('click', () => {
  points = [];
  hull = [];
  draw();
  updateStats();
});

canvas.addEventListener('click', (e) => {
  const rect = canvas.getBoundingClientRect();
  const x = e.clientX - rect.left;
  const y = e.clientY - rect.top;
  points.push({ x, y, src: 'pixel' });
  autoCompute();
});


// ========= Geometry Helpers =========
function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }
function nearlyEqual(a, b, eps) { return Math.abs(a - b) <= eps; }
function cross(o, a, b) { return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x); }


// Remove duplicates within epsilon grid
function dedupe(pts, eps) {
  const grid = new Map();
  const key = (p) => `${Math.round(p.x / eps)}:${Math.round(p.y / eps)}`;
  const out = [];
  for (const p of pts) {
    const k = key(p);
    if (!grid.has(k)) { grid.set(k, true); out.push(p); }
  }
  return out;
}

// Normalize input: if values look like lat/lon (small ranges), scale to canvas
function normalizeInputPoints(arr) {
  if (!Array.isArray(arr)) return [];
  // Determine bounds
  let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
  for (const p of arr) {
    if (!isFinite(p.x) || !isFinite(p.y)) continue;
    minX = Math.min(minX, p.x); maxX = Math.max(maxX, p.x);
    minY = Math.min(minY, p.y); maxY = Math.max(maxY, p.y);
  }
  if (!isFinite(minX) || !isFinite(minY)) return [];
  const w = canvas.width, h = canvas.height;
  const pad = 30;
  const sx = (w - 2 * pad) / (maxX - minX || 1);
  const sy = (h - 2 * pad) / (maxY - minY || 1);
  const s = Math.min(sx, sy);
  const tx = (w - s * (maxX + minX)) / 2;
  const ty = (h - s * (maxY + minY)) / 2;
  return arr.map(p => ({ x: s * p.x + tx, y: h - (s * p.y + ty), src: p.src ?? 'pixel' }));
}


function randn() {
  let u = 0, v = 0;
  while (u === 0) u = Math.random();
  while (v === 0) v = Math.random();
  return Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
}


function genRandomPoints(n = 50, sigma = 0) {

  const pts = Array.from({ length: n }, () => ({
    x: 50 + Math.random() * (canvas.width - 100),
    y: 50 + Math.random() * (canvas.height - 100),
    src: 'pixel'
  }));
  if (sigma > 0) {
    for (const p of pts) {
      p.x += randn() * sigma;
      p.y += randn() * sigma;
    }
  }
  return pts;
}

// ========== Robust Graham’s Scan ===========
function grahamScanRobust(pts, epsilon = 1e-9) {
  pts = pts.slice();
  if (pts.length <= 1) return pts;


  // Deduplicate near-duplicates
  const epsForDedupe = Math.max(epsilon * 1000, 1e-6);
  pts = dedupe(pts, epsForDedupe);
  if (pts.length <= 2) return pts;


  //  Find pivot (lowest y, then lowest x)
  let pivot = pts[0];
  for (const p of pts) {
    if (p.y < pivot.y - epsilon || (nearlyEqual(p.y, pivot.y, epsilon) && p.x < pivot.x - epsilon)) {
      pivot = p;
    }
  }


  //  Sort by polar angle around pivot, tie-break by distance
  function angle(a) { return Math.atan2(a.y - pivot.y, a.x - pivot.x); }
  function dist2(a) { const dx = a.x - pivot.x, dy = a.y - pivot.y; return dx * dx + dy * dy; }


  pts.sort((a, b) => {
    const A = angle(a), B = angle(b);
    if (!nearlyEqual(A, B, epsilon)) return A - B;
    return dist2(a) - dist2(b);
  });


  // 3) Build stack
  const stack = [];
  for (const p of pts) {
    while (stack.length >= 2) {
      const c = cross(stack[stack.length - 2], stack[stack.length - 1], p);
      if (c > epsilon) break;
      if (Math.abs(c) <= epsilon) {
        const last = stack[stack.length - 1];
        const d1 = (last.x - stack[stack.length - 2].x) ** 2 + (last.y - stack[stack.length - 2].y) ** 2;
        const d2 = (p.x - stack[stack.length - 2].x) ** 2 + (p.y - stack[stack.length - 2].y) ** 2;
        if (d2 >= d1) stack.pop(); else break;
      } else {
        stack.pop();
      }
    }
    stack.push(p);
  }

  if (stack.length >= 3) {

    while (stack.length >= 3) {
      const c = cross(stack[stack.length - 2], stack[stack.length - 1], stack[0]);
      if (c > epsilon) break;
      stack.pop();
    }
  }
  return stack;
}

function computeCentroid(poly) {
  if (!poly || poly.length < 3) return null;
  let area = 0, cx = 0, cy = 0;
  for (let i = 0; i < poly.length; i++) {
    const a = poly[i], b = poly[(i + 1) % poly.length];
    const crossab = a.x * b.y - a.y * b.x;
    area += crossab;
    cx += (a.x + b.x) * crossab;
    cy += (a.y + b.y) * crossab;
  }
  area *= 0.5;
  if (Math.abs(area) < 1e-12) return null;
  cx /= (6 * area); cy /= (6 * area);
  return { x: cx, y: cy };
}

function draw() {

  ctx.fillStyle = '#0e1430';
  ctx.fillRect(0, 0, canvas.width, canvas.height);

  drawGrid();

  if (hull.length >= 2) {
    ctx.lineWidth = 2;
    ctx.strokeStyle = '#5aa9e6';
    ctx.beginPath();
    ctx.moveTo(hull[0].x, hull[0].y);
    for (let i = 1; i < hull.length; i++) ctx.lineTo(hull[i].x, hull[i].y);
    ctx.closePath();
    ctx.stroke();
  }


  const centroid = computeCentroid(hull);
  if (centroid) {
    ctx.fillStyle = '#ffd166';
    ctx.beginPath();
    ctx.arc(centroid.x, centroid.y, 4, 0, Math.PI * 2);
    ctx.fill();
  }



  ctx.fillStyle = '#dddddd';
  for (const p of points) {
    ctx.beginPath();
    ctx.arc(p.x, p.y, 3, 0, Math.PI * 2);
    ctx.fill();
  }
}

function drawGrid() {
  const step = 50;
  ctx.save();
  ctx.strokeStyle = 'rgba(255,255,255,0.06)';
  ctx.lineWidth = 1;
  for (let x = 0; x <= canvas.width; x += step) {
    ctx.beginPath(); ctx.moveTo(x, 0); ctx.lineTo(x, canvas.height); ctx.stroke();
  }
  for (let y = 0; y <= canvas.height; y += step) {
    ctx.beginPath(); ctx.moveTo(0, y); ctx.lineTo(canvas.width, y); ctx.stroke();
  }
  ctx.restore();
}


function computeHull() {
  const epsilon = parseFloat(epsInput.value || '1e-9');
  hull = grahamScanRobust(points, epsilon);
  draw();
  updateStats();
}
function autoCompute() {
  if (realtimeInput.checked) { computeHull(); }
  else { draw(); updateStats(); }
}


function updateStats() {
  const el = document.getElementById('stats');
  let area = 0;
  if (hull.length >= 3) {
    for (let i = 0; i < hull.length; i++) {
      const a = hull[i], b = hull[(i + 1) % hull.length];
      area += a.x * b.y - a.y * b.x;
    }
    area = Math.abs(area) / 2;
  }
  el.textContent = `Points: ${points.length}\nHull vertices: ${hull.length}\nArea (px²): ${area.toFixed(2)}\nEpsilon: ${epsInput.value}`;
}

draw();