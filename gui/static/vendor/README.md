Bundled so the GUI works offline (no requests to external sites):

* `three.module.js`, `OrbitControls.js` — three.js r160 (0.160.0), MIT licence,
  https://github.com/mrdoob/three.js, from cdn.jsdelivr.net/npm/three@0.160.0
  (build/three.module.js and examples/jsm/controls/OrbitControls.js). `three.module.js` is unmodified; in `OrbitControls.js` one line of `getZoomScale` is changed
  (marked "Tessera"): r160 divided the wheel step by `devicePixelRatio | 0`, which is zero on a page zoomed out
  below 100 %, so one wheel step sent the camera to the target or to infinity.
