// FINAL version used (PREREG 158 + deviation): run on vizier.cfa.harvard.edu with window._sparcNames set (77 names
// from ../host_or_medium/data/sparc_groups_KT17.csv). Deviation: catalogue 'Dist' is missing for 11,993 of 15,004 rows,
// so group distance = mean of members' Dist if any, else group velocity VLS / 75 (floor 0.5 Mpc) [6,879 groups].
// All members of a group sit at the group distance; same-group separations x 1.22 (deprojection).
const tx = await (await fetch('/viz-bin/asu-tsv?-source=J/ApJ/843/16/table3&-out.max=unlimited&-out=PGC,Name,RAJ2000,DEJ2000,logK,Dist,PGC1,VLS')).text();
const raw = tx.split('\n').filter(l=>/^\s*\d+\t/.test(l)).map(l=>l.split('\t').map(s=>s.trim()));
const R = raw.map(r=>({pgc:r[0], name:r[1], ra:+r[2], de:+r[3], lk:parseFloat(r[4]), d:parseFloat(r[5]), g:r[6], v:parseFloat(r[7])})).filter(o=>!isNaN(o.lk));
const gd = {}, gv = {}; for (const o of R) { if (!isNaN(o.d)) (gd[o.g] = gd[o.g] || []).push(o.d); gv[o.g] = o.v; }
const gdist = {}; for (const o of R) if (!(o.g in gdist)) gdist[o.g] = gd[o.g] ? gd[o.g].reduce((a,b)=>a+b,0)/gd[o.g].length : Math.max(gv[o.g]/75, 0.5);
const rad = Math.PI/180, G = 6.674e-11, Msun = 1.989e30, Mpc = 3.0857e22, a0 = 1.2e-10, Ups = 0.6;
const xyz = (ra, de, d) => [d*Math.cos(de*rad)*Math.cos(ra*rad), d*Math.cos(de*rad)*Math.sin(ra*rad), d*Math.sin(de*rad)];
for (const o of R) o.P = xyz(o.ra, o.de, gdist[o.g]);
const canon = n => n.replace(/\s/g,'').toUpperCase().replace(/([A-Z\-])0*(\d+)/g,'$1$2');
const idx = {}; for (const o of R) idx[canon(o.name)] = o;
function field(t, Rmax) {
  let v = [0,0,0], s = 0, mx = 0;
  for (const o of R) {
    if (o.pgc === t.pgc) continue;
    let sep = o.P.map((q,i)=>q-t.P[i]); if (o.g === t.g) sep = sep.map(x=>x*1.22);
    const r = Math.hypot(...sep); if (r > Rmax || r < 1e-3) continue;
    const g = G*Ups*Math.pow(10, o.lk)*Msun/Math.pow(r*Mpc, 2);
    v = v.map((x,i)=>x + g*sep[i]/r); s += g; mx = Math.max(mx, g);
  }
  return [Math.log10(Math.hypot(...v)/a0), Math.log10(s/a0), Math.log10(mx/a0)];
}
const out = []; for (const n of window._sparcNames) { const t = idx[canon(n)]; if (!t) continue;
  out.push([n, ...field(t,5).map(x=>x.toFixed(2)), ...field(t,10).map(x=>x.toFixed(2))].join(',')); }
window._field = out;
