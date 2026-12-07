// Public, aggregate-only author-review preflight. No protected data or new fits.
// Usage: node scripts/check_focused_review_package.mjs
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const read = rel => fs.readFileSync(path.join(root, rel), 'utf8');
const fail = message => { throw new Error(message); };
const siPath = 'manuscript/SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md';
const mapPath = 'provenance/FOCUSED_SI_TABLE_MAP_20261205.json';
const reviewDocs = ['README.md', 'manuscript/MANUSCRIPT_AUTHOR_REVIEW.md',
  'manuscript/MANUSCRIPT_AUTHOR_REVISED_20261207.md',
  siPath, 'manuscript/FOCUSED_FIGURE_CAPTIONS.md'];
const tableBlocks = s => [...s.matchAll(/(?:^\|[^\n]*\|\r?\n)+/gm)]
  .map(m => m[0].trimEnd());
const map = JSON.parse(read(mapPath));
const si = tableBlocks(read(siPath));
if (map.tables.length !== 20 || si.length !== 21 ||
    !si[20].startsWith('| Main figure | Support | Reproducibility |')) {
  fail('Expected twenty empirical SI tables plus one editorial figure index.');
}
let nRows = 0;
const reports = new Map();
for (const [i, entry] of map.tables.entries()) {
  if (entry.table !== 'S' + (i + 1)) fail('SI table sequence differs.');
  if (!/^[A-Z0-9_]+$/.test(entry.source)) fail('Invalid evidence filename.');
  const rel = 'evidence/' + entry.source + '.md';
  if (!reports.has(rel)) reports.set(rel, tableBlocks(read(rel)));
  const rows = si[i].split('\n').length - 2;
  if (rows !== entry.rows || !reports.get(rel).includes(si[i])) {
    fail(entry.table + ': table text or row count differs from ' + rel);
  }
  nRows += rows;
}
if (nRows !== 157) fail('Frozen empirical SI row total differs.');
let relativeLinks = 0;
for (const doc of reviewDocs) {
  for (const match of read(doc).matchAll(/\]\(([^)\s]+)\)/g)) {
    const link = match[1];
    if (/^(https?:|mailto:|#)/i.test(link)) continue;
    const target = path.resolve(root, path.dirname(doc),
      decodeURIComponent(link.split('#')[0]));
    if (!target.startsWith(root + path.sep) || !fs.existsSync(target)) {
      fail(doc + ': missing or out-of-package relative link ' + link);
    }
    relativeLinks++;
  }
}
const render = spawnSync(process.execPath,
  [path.join(root, 'scripts/render_focused_review_figures.mjs'), '--check'],
  { cwd: root, encoding: 'utf8' });
if (render.error || render.status !== 0) {
  fail('Focused figure replay failed: ' +
    (render.error?.message || render.stderr || render.stdout));
}
const figurePaths = Array.from({ length: 4 }, (_, i) =>
  'figures/focused_review/figure_' + (i + 1) + '.svg');
const checked = [...reviewDocs, mapPath, ...reports.keys(),
  'figures/focused_review/inputs.json',
  'figures/author_review/disputed_membership_envelope_inputs.json',
  'scripts/render_focused_review_figures.mjs', ...figurePaths];
const sha256 = Object.fromEntries(checked.map(rel => [rel,
  createHash('sha256').update(fs.readFileSync(path.join(root, rel))).digest('hex')]));
console.log(JSON.stringify({
  status: 'aggregate_author_review_preflight_passed',
  relative_links_checked: relativeLinks,
  empirical_si_tables: map.tables.length,
  empirical_si_rows: nRows,
  source_reports: reports.size,
  editorial_figure_index_excluded: true,
  renderer: render.stdout.trim(),
  sha256,
  limits: 'Current aggregate-file consistency only; not protected biological re-estimation, visual proof, native-label adjudication, rights clearance, author approval, or submission approval.'
}, null, 2));
