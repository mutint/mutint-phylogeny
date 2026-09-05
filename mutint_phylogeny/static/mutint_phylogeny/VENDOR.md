# Vendored assets

Committed rather than fetched from a CDN so a deployment works with no outbound network,
the same reason `igv.min.js` is vendored in mutint-core.

| file | source | sha256 |
|---|---|---|
| `phylotree.min.js` | `https://cdn.jsdelivr.net/npm/phylotree@2.6.0/dist/phylotree.min.js` | `91b66daf…` |
| `phylotree.css` | `https://cdn.jsdelivr.net/npm/phylotree@2.6.0/dist/phylotree.css` | `38c1984d…` |
| `underscore-umd-min.js` | `https://cdn.jsdelivr.net/npm/underscore@1.13.7/underscore-umd-min.js` | `c12dae55…` |
| `lodash.min.js` | `https://cdn.jsdelivr.net/npm/lodash@4.17.21/lodash.min.js` | `a9705dfc…` |

phylotree.js is MIT. **d3 v7 is bundled inside `phylotree.min.js`** — the UMD factory takes only
`(exports, underscore, lodash)`, and the sole `d3.` in the file is inside an error string. So
this does not collide with the d3 3.5.1 that mutint-needle vendors for the needle plot (which
was in mutint-core when this was written).

**Load order matters.** The UMD factory reads underscore from `window._` and lodash from
`window._$1` — two libraries that both normally claim `_`. Load underscore, then lodash, then
`window._$1 = _.noConflict();` (which hands `_` back to underscore), then phylotree.

`dist/` only. Never vendor jsDelivr's `/+esm` build: it contains hard `import … from
"/npm/d3@7.9.0/+esm"` CDN URLs and is not offline-viable.
