// Sanity tests for the CORE MATH block shipped inside index.html.
// The block is extracted from the HTML so tested code === shipped code.
'use strict';
const fs = require('fs');
const path = require('path');

const html = fs.readFileSync(path.join(__dirname, '..', 'index.html'), 'utf8');
const m = html.match(/\/\/ === CORE MATH \(tested\) ===([\s\S]*?)\/\/ === END CORE MATH ===/);
if(!m) { console.error('CORE MATH block not found'); process.exit(1); }
const M = new Function(m[1] + '\nreturn {buildEdges, identity, rotate, orthonormalize, projectAll, ballVolumes, comb, PD, D3};')();

let failures = 0;
function check(name, cond, detail){
  if(cond) console.log('  ok  ' + name);
  else { console.log('  FAIL ' + name + (detail ? ' — ' + detail : '')); failures++; }
}

// deterministic PRNG so runs are reproducible
let seed = 42;
function rnd(){ seed = (seed * 1103515245 + 12345) & 0x7fffffff; return seed / 0x7fffffff; }

// --- 1. edge structure -------------------------------------------------
console.log('edges:');
for(let n = 4; n <= 13; n++){
  const e = M.buildEdges(n);
  const expect = n * 2 ** (n - 1);
  let singleBit = true;
  for(let i = 0; i < e.count; i++){
    const d = e.a[i] ^ e.b[i];
    if((d & (d - 1)) !== 0 || d !== (1 << e.axis[i])) { singleBit = false; break; }
  }
  check(`n=${n} count=${e.count}`, e.count === expect && singleBit, `expected ${expect}`);
}

// --- 2. Gray-code walk vs naive per-vertex projection -------------------
console.log('projection (gray walk vs naive):');
function naiveProject(R, n, mode, phi, v){
  const s = 1 / Math.sqrt(n);
  const rot = [];
  for(let r = 0; r < n; r++){
    let acc = 0;
    for(let c = 0; c < n; c++) acc += R[r * n + c] * (((v >> c) & 1) ? s : -s);
    rot[r] = acc;
  }
  if(mode === 'petrie'){
    let px = 0, py = 0;
    for(let k = 0; k < n; k++){
      const sg = ((v >> k) & 1) ? 1 : -1;
      px += sg * Math.cos(Math.PI * k / n + phi);
      py += sg * Math.sin(Math.PI * k / n + phi);
    }
    return [px, py];
  }
  let S = 1;
  for(let d = n - 1; d >= 3; d--) S *= M.PD / (M.PD - rot[d]);
  S = Math.min(20, Math.max(0.05, S));
  let z = rot[2] * S; z = Math.min(5, Math.max(-5, z));
  const f3 = M.D3 / (M.D3 - z);
  return [rot[0] * S * f3, rot[1] * S * f3];
}
for(const n of [4, 6, 9]){
  const R = M.identity(n);
  for(let i = 0; i < 300; i++){
    const a = Math.floor(rnd() * n); let b = Math.floor(rnd() * n);
    if(a === b) b = (b + 1) % n;
    M.rotate(R, n, a, b, (rnd() - 0.5) * 2);
  }
  const V = 1 << n;
  const xy = new Float32Array(V * 2), shade = new Float32Array(V);
  for(const mode of ['persp', 'petrie']){
    M.projectAll(R, n, mode, 0.37, xy, shade);
    let maxErr = 0;
    for(let v = 0; v < V; v++){
      const [px, py] = naiveProject(R, n, mode, 0.37, v);
      maxErr = Math.max(maxErr, Math.abs(px - xy[v * 2]), Math.abs(py - xy[v * 2 + 1]));
    }
    check(`n=${n} ${mode} maxErr=${maxErr.toExponential(2)}`, maxErr < 1e-5);
  }
}

// --- 2b. tower / build modes vs naive ------------------------------------
console.log('tower & build (vs naive):');
function naiveTB(n, phi, v, axes, extr){
  const h = 1 / Math.sqrt(n), rho = Math.sqrt(1 - 1 / n);
  let X = 0, Y = 0, Z = 0;
  for(let k = 0; k < axes; k++){
    const sg = ((v >> k) & 1) ? 1 : -1;
    const sc = (extr != null && k === axes - 1) ? extr : 1;
    X += sg * rho * Math.cos(2 * Math.PI * k / n + phi) * sc;
    Y += sg * h * sc;
    Z += sg * rho * Math.sin(2 * Math.PI * k / n + phi) * sc;
  }
  return [X, Y, Z];
}
for(const n of [5, 8]){
  const V = 1 << n;
  const xy = new Float32Array(V * 2), shade = new Float32Array(V);
  const phi = 0.83;
  M.projectAll(null, n, 'tower', phi, xy, shade);
  let maxErr = 0;
  for(let v = 0; v < V; v++){
    const [X, Y, Z] = naiveTB(n, phi, v, n, null);
    maxErr = Math.max(maxErr, Math.abs(X - xy[v * 2]), Math.abs(Y - xy[v * 2 + 1]), Math.abs(Z - shade[v]));
  }
  check(`tower n=${n} maxErr=${maxErr.toExponential(2)}`, maxErr < 1e-5);
}
{
  const n = 9, axes = 5, extr = 0.37, phi = 1.21;
  const V = 1 << axes;
  const xy = new Float32Array((1 << n) * 2), shade = new Float32Array(1 << n);
  M.projectAll(null, n, 'build', phi, xy, shade, axes, extr);
  let maxErr = 0;
  for(let v = 0; v < V; v++){
    const [X, Y, Z] = naiveTB(n, phi, v, axes, extr);
    maxErr = Math.max(maxErr, Math.abs(X - xy[v * 2]), Math.abs(Y - xy[v * 2 + 1]), Math.abs(Z - shade[v]));
  }
  check(`build n=9 axes=5 extr=0.37 maxErr=${maxErr.toExponential(2)}`, maxErr < 1e-5);
}
{
  // the floors claim: in tower mode, every vertex with popcount m sits at height (2m-n)·h
  const n = 6, V = 1 << n, h = 1 / Math.sqrt(n);
  const xy = new Float32Array(V * 2), shade = new Float32Array(V);
  M.projectAll(null, n, 'tower', 0.4, xy, shade);
  let ok = true;
  for(let v = 0; v < V; v++){
    let pc = 0; for(let k = 0; k < n; k++) pc += (v >> k) & 1;
    if(Math.abs(xy[v * 2 + 1] - (2 * pc - n) * h) > 1e-5){ ok = false; break; }
  }
  check('tower floors: height = (2·popcount − n)·h for all vertices', ok);
}

// --- 3. numeric stability at n=13 ---------------------------------------
console.log('stability n=13:');
{
  const n = 13, V = 1 << n;
  const R = M.identity(n);
  const xy = new Float32Array(V * 2), shade = new Float32Array(V);
  let allFinite = true, worstR = 0;
  for(let round = 0; round < 40; round++){
    for(let i = 0; i < 50; i++){
      const a = Math.floor(rnd() * n); let b = Math.floor(rnd() * n);
      if(a === b) b = (b + 1) % n;
      M.rotate(R, n, a, b, (rnd() - 0.5) * 0.4);
    }
    const maxR = M.projectAll(R, n, 'persp', 0, xy, shade);
    worstR = Math.max(worstR, maxR);
    for(let i = 0; i < V * 2; i++){
      if(!Number.isFinite(xy[i])) { allFinite = false; break; }
    }
    if(!allFinite) break;
  }
  check(`all coords finite over 2000 random rotations, maxR=${worstR.toFixed(2)}`, allFinite && worstR > 0 && worstR < 100);
}

// --- 4. orthonormality drift + Gram-Schmidt ------------------------------
console.log('orthonormalize:');
{
  const n = 13;
  const R = M.identity(n);
  for(let i = 0; i < 20000; i++){
    const a = Math.floor(rnd() * n); let b = Math.floor(rnd() * n);
    if(a === b) b = (b + 1) % n;
    M.rotate(R, n, a, b, (rnd() - 0.5) * 0.2);
  }
  const dev = (mat) => {
    let worst = 0;
    for(let i = 0; i < n; i++) for(let j = 0; j < n; j++){
      let d = 0;
      for(let c = 0; c < n; c++) d += mat[i * n + c] * mat[j * n + c];
      worst = Math.max(worst, Math.abs(d - (i === j ? 1 : 0)));
    }
    return worst;
  };
  const before = dev(R);
  M.orthonormalize(R, n);
  const after = dev(R);
  check(`drift before=${before.toExponential(2)} after=${after.toExponential(2)}`, before < 1e-4 && after < 1e-9);
}

// --- 5. ball volumes & combinatorics -------------------------------------
console.log('formulas:');
{
  const V = M.ballVolumes(13);
  check('V2 = π', Math.abs(V[2] - Math.PI) < 1e-12);
  check('V5 ≈ 5.263789', Math.abs(V[5] - 5.2637890) < 1e-6);
  check('V13 ≈ 0.910629', Math.abs(V[13] - 0.9106288) < 1e-6);
  check('V5 is the maximum', V.every((v, i) => i === 5 || v <= V[5]));
  check('C(13,2) = 78', M.comb(13, 2) === 78);
  check('C(13,3)·2^10 = 292,864 cubes', M.comb(13, 3) * 2 ** 10 === 292864);
}

console.log(failures === 0 ? '\nALL TESTS PASSED' : `\n${failures} FAILURE(S)`);
process.exit(failures === 0 ? 0 : 1);
