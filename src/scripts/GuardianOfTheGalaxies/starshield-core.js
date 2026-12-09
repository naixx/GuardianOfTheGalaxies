/*
 * starshield-core.js -- pure-JavaScript core of starshield: galaxy catalogs, a galaxy
 * mask, and the restoration of what a star-removal network took from galaxies.
 * Part of Guardian of the Galaxies for PixInsight.
 *
 * Copyright (C) 2026 naixx
 * SPDX-License-Identifier: AGPL-3.0-or-later
 *
 * This program is free software: you can redistribute it and/or modify it
 * under the terms of the GNU Affero General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or (at your
 * option) any later version.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero General Public License
 * for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program. If not, see <https://www.gnu.org/licenses/>.
 *
 * Loaded two ways, so it must stay a plain script: textually included into a
 * PixInsight V8 script, and run in node through vm.runInThisContext().
 * No require/import/exports, no preprocessor lines, no PixInsight objects, no
 * console, no file I/O. Everything is exposed through the global StarshieldCore.
 *
 * PixInsight preprocessor caveat: macros defined before the include are
 * substituted in this file's text too. Do not define macros named like the
 * parameter keys below (EXTENT_SAFETY, FEATHER, ...); keep shell constants in
 * var/const and pass them through the params object. This file uses none of
 * the macro names defined under include/pjsr, nor the usual script macros
 * for a script's version string and title.
 *
 * Conventions: images are Float32Array(width * height), row-major, index
 * j * width + i, row 0 = top. Positions are PixInsight image coordinates: x
 * right, y down, pixel (i, j) has its centre at (i + 0.5, j + 0.5). sigma is
 * the noise sigma of the original image; thresholds are in units of it.
 * S = original - starless is the removed layer, s its 3x3 box mean.
 *
 * ---------------------------------------------------------------------------
 * Catalogs and mask
 *
 * Object (catalog record): { ra, dec (deg, ICRS), maj, min (arcmin; min === maj
 *   when the axis ratio is unknown; maj 0 or null: no catalogued size), pa
 *   (deg east of north, or null), mag (or null), name ("<a>/<b>" for NGC-IC
 *   rows collapsed by PGC), pgc (or null), source ("ngcic" | "pgc" | "sga"),
 *   type (NGC-IC Type, ngcic only) }. "pgc" and "sga" records come from the
 *   caller (online catalogs) as plain records of this form.
 * Cone: { ra, dec, radius } in deg; inside = angular separation <= radius.
 * toPixel(raDeg, decDeg) -> { x, y } | null: the image's WCS, e.g.
 *   function (ra, dec) { return metadata.Convert_RD_I(new Point(ra, dec), true); }
 *   A non-finite coordinate counts as unprojectable.
 *
 * Mask params (params(); unknown keys throw):
 *   EXTENT_SAFETY         1.4   multiplies both pixel semi-axes
 *   FEATHER               0.35  width of the soft edge, in units of the semi-axis
 *   MIN_RADIUS_PX         14    floor for circle radius / ellipse minor semi-axis
 *   MAX_PROTECT_ARCMIN    3     objects with maj above this are not drawn; null = no cut
 *   MERGE_RADIUS_ARCSEC   20    positional merge radius (ngcic records without PGC)
 *   MERGE_DIAMETER_FACTOR 2     positional merge: max(maj) / min(maj) at most this
 *   MERGE_EXTRA_RADIUS_ARCSEC 5 an extra record this close to a kept record is a
 *                               duplicate; 0 = off
 *
 * StarshieldCore.version, DEFAULTS, params(overrides) -> p
 * parseNgcIc(text, opts) -> { objects, stats }
 *   PixInsight's NGC-IC.csv: rows of Type Galaxy / Galaxy pair / Galaxy triplet
 *   with a diameter (in opts.cone if given); rows sharing a PGC number collapse
 *   into the first one, names joined with "/".
 * mergeCatalogs(ngcic, extra, params) -> { objects, stats }
 *   extra: plain records with source "pgc" or "sga" (any other throws), in
 *   priority order (all "pgc" first, then "sga").
 *   (a) ngcic records win: an extra record is dropped when its PGC number is an
 *       ngcic record's; for an ngcic record without PGC, the nearest remaining
 *       extra record within MERGE_RADIUS_ARCSEC whose size is within
 *       MERGE_DIAMETER_FACTOR (both sizes known) is dropped.
 *   (b) then the extra records in order: one is dropped when a record already
 *       kept (ngcic or extra) lies within MERGE_EXTRA_RADIUS_ARCSEC. Equal PGC
 *       numbers among extra records do not drop anything by themselves.
 *   Records without a size are kept like the others. Output sorted by
 *   (ra, dec, name). stats: { input, output, sources { pgc, sga: { input, kept,
 *   droppedByPgc, droppedByPosition } }, removedByPgc, removedByPosition,
 *   nearKept (rule b), total, positional (rule a matches) }.
 * objectGeometry(obj, toPixel, params) -> { shape, x, y, a_px, b_px, theta_deg,
 *     majorEnd, minorEnd } | null
 *   Centre and sky offsets along pa (maj / 2) and pa + 90 (min / 2), projected;
 *   an ellipse when pa is known and min < maj, else a circle; semi-axes times
 *   EXTENT_SAFETY, floored by MIN_RADIUS_PX. b is drawn perpendicular to a in
 *   pixels (exact for conformal projections). null for a record without a size
 *   (maj not > 0) or when a projection fails.
 * renderMask(objects, toPixel, width, height, params) -> { mask, rows, stats }
 *   Per-pixel maximum over objects of m = smoothstep((1 + band / 2 - dn) / band),
 *   dn the normalized elliptical distance, band = max(FEATHER, 1 / b_px): 0.5
 *   on the contour. Objects above MAX_PROTECT_ARCMIN are skipped; records
 *   without a size (maj not > 0) are skipped and counted in stats.skippedInvalid.
 * Helpers: smoothstep(t), offsetSky(raDeg, decDeg, paDeg, distArcmin),
 *   separationDeg(ra1, dec1, ra2, dec2) (haversine), inCone(raDeg, decDeg, cone).
 *
 * ---------------------------------------------------------------------------
 * Restore from the removed layer
 *
 * A star-removal network removes small galaxies as if they were stars. Instead
 * of masking the catalog outline, give back only the connected part of S that
 * belongs to the catalog position; stars elsewhere in the outline stay removed.
 *
 * Restore params (restoreParams(); unknown keys throw; finite numbers >= 0,
 * *_MIN_PX <= *_MAX_PX; the mask params and the restore params do not mix):
 *   SEED_MIN_SIGMA        5     seed below this -> "nothing removed"
 *   THRESHOLD_SIGMA       1     T: only pixels with s > T are segmented
 *   HMIN_SIGMA            3     a neighbouring label merges when its peak is less
 *                               than this above the contact level
 *   SEED_RADIUS_FACTOR    0.5   seed disc rs = clamp(factor * semi-major axis,
 *   SEED_RADIUS_MIN_PX    4       SEED_RADIUS_MIN_PX, SEED_RADIUS_MAX_PX) px
 *   SEED_RADIUS_MAX_PX    10
 *   WINDOW_FACTOR         4     window half-size R = clamp(factor * semi-major
 *   WINDOW_PAD_PX         30      axis + WINDOW_PAD_PX, WINDOW_MIN_PX,
 *   WINDOW_MIN_PX         30      WINDOW_MAX_PX) px
 *   WINDOW_MAX_PX         400
 *   WINDOW_REGROW         1     redo an object with R doubled while its region
 *                               touches a window edge inside the frame; 0 = off
 *   FOOTPRINT_BOX_R       2     skirt growth: box radius of the |S| footprint
 *   FOOTPRINT_SIGMA       0.02  skirt growth: footprint threshold (low, so that
 *                               no faint ring is left outside a region)
 *   GROW_MIN_PX           20    the object's growth limit: max(GROW_MIN_PX,
 *   GROW_FACTOR           3       GROW_FACTOR * its equivalent radius) steps
 *   GROW_OTHER_FACTOR     1.5   other labels grow at most this * their own
 *                               equivalent radius: a small collar, so that a
 *                               star near a galaxy does not take its halo
 *   NEIGHBOUR_GUARD_PX    6     restoreLayer: guard band next to other labels;
 *                               0 = off
 *   NEIGHBOUR_MARGIN_SIGMA 1    margin of the mirror caps (guard, star discs)
 *   CAP_RESIDUAL_SIGMA    3     restoreLayer: residual S - s kept in a capped
 *                               pixel, at most
 *   DILATE_OTHER_LABELS   0     1 = the soft edge may dilate into other labels
 *   (STAR_*, DIFFUSE_* and INVERSE_* params: see below)
 *
 * RESTORE_DEFAULTS, restoreParams(overrides) -> p
 * noiseSigma(data, width, height, step) -> { median, mad, sigma, samples, step }
 *   Median and 1.4826 * MAD of the finite samples on a grid of step (default 7);
 *   pass the original image.
 * restoreWeights(original, starless, width, height, objects, scaleArcsec, sigma,
 *     overrides) -> { weights, rows, stats }
 *   objects: [{ name, x, y, maj, ... }] (pixel position, maj in arcmin). Inputs
 *   are not modified. Per object (rows in input order; status "restored" |
 *   "nothing removed" | "off-frame" | "invalid"; rows also carry the seed, the
 *   region before and after growth, its neighbours and the window used):
 *   1 window of half-size R around the position, s on it; seed = the brightest
 *     s within rs of the position (ties: first in row order).
 *   2 watershed of {s > T}: pixels in descending s; a pixel joins the label of
 *     its highest labelled neighbour (steepest ascent, so a bright star next to
 *     a galaxy does not take the galaxy's outskirts); a neighbouring label whose
 *     peak is less than HMIN above the contact level merges into the deepest one
 *     (union-find; the test depends only on the two peaks and the contact).
 *     The region = the seed's label.
 *   3 skirt growth (StarNet removed more than the part above T): all labels of
 *     the window grow at once into the footprint (box mean of |S| above
 *     FOOTPRINT_SIGMA), one 8-connected ring per step, a pixel joining its
 *     highest neighbour's label; the object up to its limit, the other labels
 *     by a small collar. With WINDOW_REGROW the window is doubled while the
 *     region touches an inner window edge.
 *   4 the region dilated by one pixel (not into other labels) and 3x3-averaged
 *     on the frame: weight 1 on the region, a soft edge of at most 2 px.
 *   Objects combine by per-pixel maximum. No size cut.
 * composeRestored(original, starless, weights) -> Float32Array
 *   starless + (original - starless) * weights; where the weight is 0 the
 *   starless sample is copied.
 *
 * ---------------------------------------------------------------------------
 * Stars: a list of known stars (e.g. sources of an astrometric catalog that
 * pass a proper-motion / parallax criterion, filtered by the caller); stars
 * on or at a catalog galaxy are not given back.
 *
 * Which listed stars are in the image: a catalog lists stars by a magnitude
 * of its own band, and through another filter (narrowband above all) many of
 * them leave nothing on the frame; others the network did not remove (it
 * kept a saturated core). Every function that takes stars first leaves out a
 * listed star inside the frame without removed light: no pixel within
 * STAR_MATCH_PX of its position has S >= STAR_DETECT_SIGMA * sigma. Such a
 * star needs no mask, and a disc there would only replace the original by a
 * smooth level. A star outside the frame cannot be judged and is kept. The
 * stats count the stars left out (notInImage, starsNotInImage).
 *
 * Star params (in RESTORE_DEFAULTS):
 *   STAR_RING_SIGMA       1     ring-median threshold of the radius model
 *   STAR_R_MIN_PX         2     clamps of r_cut (STAR_R_MAX_PX is also the
 *   STAR_R_MAX_PX         50      largest ring measured)
 *   STAR_BIN_MAG          0.5   magnitude bin width
 *   STAR_BIN_MIN_STARS    5     bins with fewer measured stars are not used
 *   STAR_BIN_QUANTILE     0.75  per-bin statistic of the measured radii
 *   STAR_MATCH_PX         2.5   a label is a star label when its peak lies this
 *                               close to a listed star
 *   STAR_DETECT_SIGMA     5     a listed star is in the image when S reaches
 *                               this within STAR_MATCH_PX; 0 = keep every star
 *   STAR_ANNULUS_PX       2     annulus [r_cut, r_cut + this] for the cap level L
 *   STAR_KEEP_FACTOR      1.25  a star on the seed is kept when galaxy light
 *                               lies farther than this * r_cut from every star
 *
 * starRadiusModel(original, starless, width, height, stars, sigma, options)
 *     -> { knots, table, valid, fallback, fallbackReason, rMin, rMax, ..., stats }
 *   Listed stars in the image, in the frame and outside the objects' windows
 *   (when options.objects are given) are measured: the radius where the ring
 *   median of S falls below STAR_RING_SIGMA. Isolation is scaled to the star:
 *   its rings are used out to the nearest other listed star in the image (at
 *   most STAR_R_MAX_PX), and a star whose radius lies beyond that is crowded.
 *   In a dense field this keeps every star whose neighbours lie outside its
 *   own radius, where a fixed isolation distance would keep none. Per
 *   magnitude bin a quantile of the radii, made monotone (brighter -> not
 *   smaller), clamped. The model is measured on the frame itself, so it
 *   follows the filter: through a narrowband filter a star of a given
 *   magnitude is fainter and smaller. The model is plain data ({ knots, rMin,
 *   rMax } suffice).
 *   No bin with STAR_BIN_MIN_STARS stars: valid false, fallback true, a reason,
 *   and one flat knot, never STAR_R_MAX_PX: the STAR_BIN_QUANTILE quantile of
 *   all measured radii; with none measured, of the radii where the lower
 *   quartile over azimuth (which tolerates neighbours) falls below the
 *   threshold; with none of those either, STAR_R_MIN_PX.
 * starCutRadius(model, mag) -> r_cut px
 *   Linear between knots, extrapolated with the slope of the two brightest
 *   knots at the bright end, flat at the faint end, clamped; rMax for a
 *   hand-made model without knots (starRadiusModel always gives one).
 *
 * restoreLayer(original, starless, width, height, objects, scaleArcsec, sigma,
 *     options) -> { layer, weights, rows, stats }
 *   options: { overrides, stars, starModel, returnWeights, inspect }. The same
 *   objects, segmentation and weights as restoreWeights (with listed stars the
 *   seed prefers non-star labels), plus the layer to add to the starless image.
 *   The layer is Float64 so that, without stars and guard, composeFromLayer
 *   equals composeRestored bit for bit (a Float32 layer would round twice).
 *   Caps, in delta form (capS a level of s; the smallest cap holding a pixel):
 *   s <= capS: w * S; else w * max(0, capS + min(S - s, CAP_RESIDUAL_SIGMA *
 *   sigma)): the smooth excess above the cap is removed and the pixel noise is
 *   kept, so the sharp core of a star does not come back. Mirror = the pixel
 *   mirrored through the seed pixel.
 *   - Neighbour guard: region pixels near another label are capped at their
 *     mirror's s plus a margin, when the mirror is an unguarded region pixel.
 *   - Star discs (d < r_cut): capped at the mirror, else at the annulus level L
 *     when L is below SEED_MIN; inside a bright body (L >= SEED_MIN) the star
 *     stays, since a cut would leave a flat disc. "star only" when nothing but
 *     stars would be given back.
 *   - A star on the seed is all or nothing: kept when s reaches SEED_MIN
 *     beyond STAR_KEEP_FACTOR * r_cut of every listed star, else "star only".
 *   Where S < 0 the layer is S * W, uncapped.
 * composeFromLayer(starless, layer) -> Float32Array
 *   starless + layer, never below min(starless, 0): where the starless sample
 *   is near 0 a negative layer (a smooth level below 0 under a star) creates
 *   no negative sample. Where the layer is 0 the starless sample is copied.
 *
 * ---------------------------------------------------------------------------
 * Diffuse halo layer: the large smooth parts of big halos that StarNet removed
 * away from the catalog position (the object restore cannot give them back).
 *
 * Params (in RESTORE_DEFAULTS):
 *   DIFFUSE_STAR_FACTOR    1.5   basic invalid disc of a listed star, in r_cut
 *   DIFFUSE_OPEN_PX        12    half-size of the opening window (px, integer)
 *   DIFFUSE_BRIGHT_RCUT_PX 10    stars with r_cut >= this get a measured extent;
 *                                so does a star brighter than the brightest
 *                                knot of a measured model (r_cut extrapolated)
 *   DIFFUSE_EXTENT_MAX     6     first extent profile range, in r_cut
 *   DIFFUSE_EXTENT_CAP_PX  400   the range doubles up to this (px) while the
 *                                profile still falls at its end
 *   DIFFUSE_EXTENT_SIGMA   0.2   r_ext: profile within this of its far level
 *   DIFFUSE_EXTENT_MARGIN  1.15  invalid disc at least this * r_ext
 *   DIFFUSE_LEVEL_CAP      0     1 = also the bright-star level cap (step 4)
 *   DIFFUSE_BRIGHT_FACTOR  2     step 4 only: cap disc F * r_cut, level from the
 *                                ring [F, F + 1] * r_cut
 *   DIFFUSE_MIN_SIGMA      0.05  values below this become 0
 *   DIFFUSE_MIN_VALID      0.1   an erosion window with a smaller fraction of
 *                                valid pixels gives 0; 0 = off
 *
 * diffuseLayer(original, starless, width, height, sigma, options)
 *     -> { layer: Float32Array, stats }
 *   options: { overrides, stars, starModel }. Inputs untouched; deterministic.
 *   1 s (frame edges replicated).
 *   2 invalid pixels: listed stars' discs, DIFFUSE_STAR_FACTOR * r_cut, for a
 *     bright star at least DIFFUSE_EXTENT_MARGIN * r_ext, with r_ext measured
 *     where the azimuthal median profile of s settles to its far level (a
 *     bright star's wing reaches beyond any fixed multiple of r_cut). The
 *     profile range grows while the profile still falls at its end, so a star
 *     far brighter than any measured one gets its footprint from its own
 *     profile, not from the extrapolated r_cut; a star on a flat plateau keeps
 *     the plateau as its far level.
 *   3 grey opening of s over valid pixels on a 2x2-binned grid (a bin holds the
 *     minimum of its valid pixels), two box blurs, bilinear back to full
 *     resolution, clamp >= 0. An erosion window that is almost all invalid
 *     gives 0: its few valid pixels (e.g. a diffraction spike at the window's
 *     corner) are no evidence. The middle of a large disc stays 0: nothing is
 *     restored right at a bright star.
 *   4 optional level cap inside bright stars' discs (median of a ring around).
 *   5 values below DIFFUSE_MIN_SIGMA -> 0.
 *   Min / max filters: van Herk / Gil-Werman (linear time, windows clipped at
 *   the edges); box means by running sums. Steps 1 - 3 are shared with
 *   inverseLayer.
 *
 * ---------------------------------------------------------------------------
 * Inverse layer: keep the original everywhere and take from StarNet only the
 * stars. StarNet's changes away from stars are smooth, so the original goes
 * back without a seam.
 *
 * Params (in RESTORE_DEFAULTS; also the DIFFUSE_ star discs, extents and guard):
 *   INVERSE_OPEN_PX        6     erosion half-size (px, integer): a dome narrower
 *                                than this window counts as a star
 *   INVERSE_E0             0.1   compact excess where w starts above 0
 *   INVERSE_E1             0.3   compact excess where w reaches 1
 *   INVERSE_RECONSTRUCT    1     1 = B by reconstruction; 0 = opening + two blurs
 *   INVERSE_TWO_STAGE      0     1 = B = O + rec(s - O), O the plain opening at
 *                                full resolution (for comparison)
 *   INVERSE_W_DILATE_PX    1     w replaced by its (2r + 1)^2 maximum; 0 = off
 *   INVERSE_S_STEP         0.01  reconstruction mask floored to this step;
 *                                0 = exact
 *   INVERSE_E_FROM_OPENING 0     with INVERSE_RECONSTRUCT 0: E against the
 *                                opening before the blurs
 *   INVERSE_DISC_FILL      1     B inside listed stars' discs interpolated from
 *                                the ring around them; 0 = as reconstructed
 *   INVERSE_DISC_RING_PX   3     width of that ring (px)
 *   INVERSE_DISC_SECTORS   32    angular sectors of the ring
 *   INVERSE_DOME_FILL      1     B inside unlisted stars' footprints lowered to
 *                                the interpolation from around them; 0 = off
 *   INVERSE_DOME_MAX_PX    3000  larger footprints are left as they are
 *   INVERSE_DOME_RING_PX   2     boundary width around a footprint (px)
 *   INVERSE_FLOOR          1     where S >= 0, B >= -max(s, 0); 0 = off
 *   INVERSE_LIST_MIN_RCUT_PX 8   listed stars with r_cut below this get no
 *                                disc (a star with a measured extent keeps it)
 *
 * inverseLayer(original, starless, width, height, sigma, options)
 *     -> { layer: Float32Array, stats [, smooth, weight] }
 *   options: { overrides, stars, starModel, returnParts } (returnParts adds B
 *   and w). Inputs untouched; deterministic.
 *   1 s at full resolution.
 *   2 B, the smooth non-stellar part of s: grey opening by reconstruction, the
 *     reconstruction by dilation under s (8-connected; Vincent's hybrid
 *     algorithm) of the erosion of s (binned, over valid pixels, with the
 *     guard; 0 inside listed discs). Every feature that survives the erosion
 *     somewhere is rebuilt completely, shoulders included; a dome narrower than
 *     the window is cut at its highest saddle. The mask is floored to a small
 *     step so that the queue does not re-raise noise pixels by tiny amounts;
 *     E moves by less than one step.
 *   2b inside each listed star's disc B is interpolated from the ring around it
 *     (sector medians, inverse-distance-squared weights, at most s): the
 *     reconstruction would flood the disc to the highest level reaching it,
 *     which next to a galaxy leaves a glow on the far side.
 *   3 E = s - B; w = smoothstep((E - E0) / (E1 - E0)), 1 in listed discs, then
 *     dilated by INVERSE_W_DILATE_PX.
 *   2c inside the footprint of an unlisted star (a component of w > 0 outside
 *     listed discs) B is lowered to the interpolation from the footprint's
 *     boundary: the reconstruction fills the dome flat at its saddle, which
 *     next to a galaxy is the galaxy's level on the uphill side; w rises with
 *     the new E.
 *   4 where S < 0: S (the starless image is brighter: the original back); else
 *     S - w * max(S - B, 0), never above S (the 3x3 mean can exceed the pixel).
 *     With INVERSE_FLOOR, B >= -max(s, 0) first: the result is never below the
 *     starless image by more than was removed (next to a core that the network
 *     brightened, the erosion can put B far below zero).
 *   So what StarNet removed that is narrower than the window and is not a
 *   listed star stays removed; everything else is the original. Combine with
 *   maxLayers(objectLayer, layer), then composeFromLayer.
 *   Listed discs are for the stars the reconstruction cannot be trusted with:
 *   bright ones whose wings are wider than the window. A listed star with r_cut
 *   below INVERSE_LIST_MIN_RCUT_PX is compact, the reconstruction takes it as a
 *   dome like any unlisted star, and a disc would only replace more of the
 *   original by the smooth level. The threshold applies to the r_cut the
 *   frame's own model gives, so through a narrowband filter, where stars are
 *   small, far fewer stars get a disc. Stats: starsNotInImage,
 *   starsBelowMinRcut, starsMasked.
 *   Known limitations: a star fainter than the level difference across its
 *   footprint on a steep galaxy slope is taken for galaxy light and comes back;
 *   the top cap of a smooth peak narrower than the window is a dome and is
 *   shaved (the dome fill lowers it a little further). The window suits about
 *   2 arcsec/px and stars listed to G 16.6; a finer image scale or a shallower
 *   star catalog needs a larger INVERSE_OPEN_PX.
 *
 * maxLayers(a, b) -> new array of a's type
 *   a > 0: max(a, b) (S > 0 and the object gives the pixel back; a negative b
 *   must not undo that); a <= 0: the lower of the two if either is negative (a
 *   negative value means "the starless image is brighter: give the original
 *   back"), else b; NaN in a stays. Combines restoreLayer's layer (a) with the
 *   diffuse or the inverse layer (b).
 */
var StarshieldCore = (function () {
   "use strict";

   var D2R = Math.PI / 180;
   var R2D = 180 / Math.PI;

   var DEFAULTS = {
      EXTENT_SAFETY: 1.4,
      FEATHER: 0.35,
      MIN_RADIUS_PX: 14,
      MAX_PROTECT_ARCMIN: 3,
      MERGE_RADIUS_ARCSEC: 20,
      MERGE_DIAMETER_FACTOR: 2,
      MERGE_EXTRA_RADIUS_ARCSEC: 5
   };

   var NGCIC_TYPES = { "Galaxy": true, "Galaxy pair": true, "Galaxy triplet": true };

   // sources of the extra records of mergeCatalogs (online catalogs)
   var EXTRA_SOURCES = ["pgc", "sga"];

   // ---------------------------------------------------------------- params

   function mergeDefaults(defaults, overrides) {
      var p = {}, k;
      for (k in defaults)
         p[k] = defaults[k];
      if (overrides) {
         for (k in overrides) {
            if (!Object.prototype.hasOwnProperty.call(overrides, k))
               continue;
            if (!Object.prototype.hasOwnProperty.call(defaults, k))
               throw new Error("StarshieldCore: unknown parameter '" + k + "'");
            if (overrides[k] !== undefined)
               p[k] = overrides[k];
         }
      }
      return p;
   }

   function params(overrides) {
      return mergeDefaults(DEFAULTS, overrides);
   }

   // ---------------------------------------------------------------- math

   function smoothstep(t) {
      if (t <= 0)
         return 0;
      if (t >= 1)
         return 1;
      return t * t * (3 - 2 * t);
   }

   function clampUnit(v) {
      return v > 1 ? 1 : (v < -1 ? -1 : v);
   }

   function normRa(ra) {
      ra = ra % 360;
      return ra < 0 ? ra + 360 : ra;
   }

   // Haversine: accurate for the small separations used by the merge.
   function separationDeg(ra1, dec1, ra2, dec2) {
      var p1 = dec1 * D2R, p2 = dec2 * D2R;
      var sdp = Math.sin((p2 - p1) / 2), sdl = Math.sin((ra2 - ra1) * D2R / 2);
      var h = sdp * sdp + Math.cos(p1) * Math.cos(p2) * sdl * sdl;
      return 2 * Math.asin(Math.sqrt(h > 1 ? 1 : h)) * R2D;
   }

   // Destination point: start at (ra, dec), move distArcmin along the great
   // circle leaving with position angle paDeg (east of north).
   function offsetSky(raDeg, decDeg, paDeg, distArcmin) {
      var d = distArcmin / 60 * D2R, th = paDeg * D2R, p1 = decDeg * D2R;
      var sp1 = Math.sin(p1), cp1 = Math.cos(p1), sd = Math.sin(d), cd = Math.cos(d);
      var sp2 = clampUnit(sp1 * cd + cp1 * sd * Math.cos(th));
      var dl = Math.atan2(Math.sin(th) * sd * cp1, cd - sp1 * sp2);
      return { ra: normRa(raDeg + dl * R2D), dec: Math.asin(sp2) * R2D };
   }

   // ---------------------------------------------------------------- cone

   function compileCone(cone) {
      if (cone === null || cone === undefined)
         return null;
      var ra = +cone.ra, dec = +cone.dec, r = +cone.radius;
      if (!isFinite(ra) || !isFinite(dec) || !isFinite(r) || r < 0)
         throw new Error("StarshieldCore: bad cone " + JSON.stringify(cone));
      var d0 = dec * D2R;
      return {
         ra0: normRa(ra) * D2R,
         sinD0: Math.sin(d0),
         cosD0: Math.cos(d0),
         cosR: Math.cos(r * D2R),
         // |dec - dec0| <= separation, so this band rejects without trig
         decMin: dec - r,
         decMax: dec + r
      };
   }

   function coneContains(k, raDeg, decDeg) {
      if (decDeg < k.decMin || decDeg > k.decMax)
         return false;
      var d = decDeg * D2R;
      var cosSep = k.sinD0 * Math.sin(d) + k.cosD0 * Math.cos(d) * Math.cos(raDeg * D2R - k.ra0);
      return cosSep >= k.cosR;
   }

   function inCone(raDeg, decDeg, cone) {
      return coneContains(compileCone(cone), raDeg, decDeg);
   }

   // ---------------------------------------------------------------- NGC-IC

   function splitCsvLine(line) {
      if (line.indexOf("\"") < 0)
         return line.split(",");
      var out = [], cur = "", quoted = false;
      for (var i = 0; i < line.length; i++) {
         var ch = line.charAt(i);
         if (quoted) {
            if (ch === "\"") {
               if (line.charAt(i + 1) === "\"") {
                  cur += "\"";
                  i++;
               } else
                  quoted = false;
            } else
               cur += ch;
         } else if (ch === "\"")
            quoted = true;
         else if (ch === ",") {
            out.push(cur);
            cur = "";
         } else
            cur += ch;
      }
      out.push(cur);
      return out;
   }

   function fieldAt(fields, idx) {
      var v = fields[idx];
      return v === undefined ? "" : v.trim();
   }

   function numOrNull(s) {
      if (s === "")
         return null;
      var v = Number(s);
      return isFinite(v) ? v : null;
   }

   function parsePgc(s) {
      var m = /^PGC\s*(\d+)$/i.exec(s);
      return m ? parseInt(m[1], 10) : null;
   }

   function parseNgcIc(text, opts) {
      opts = opts || {};
      if (typeof text !== "string")
         throw new Error("parseNgcIc: text must be a string");
      var cone = compileCone(opts.cone);
      if (text.charCodeAt(0) === 0xFEFF)
         text = text.slice(1);
      var lines = text.split("\n");
      var header = splitCsvLine(lines[0].replace(/\r$/, ""));
      var col = {};
      for (var h = 0; h < header.length; h++)
         col[header[h].trim()] = h;
      var required = ["id", "alpha", "delta", "magnitude", "diameter", "axisRatio", "posAngle", "Type", "PGC"];
      for (var q = 0; q < required.length; q++)
         if (col[required[q]] === undefined)
            throw new Error("parseNgcIc: column '" + required[q] + "' missing in header");

      var stats = {
         rows: 0, typed: 0, noDiameter: 0, noPosition: 0, outsideCone: 0, passed: 0,
         byType: {}, withRatioAndPa: 0, withoutPa: 0, withPaNoRatio: 0, noPgc: 0,
         objects: 0, collapsedGroups: []
      };
      var objects = [];
      var byPgc = {};       // pgc -> index in objects
      var namesByPgc = {};  // pgc -> [names]
      var pgcOrder = [];

      for (var li = 1; li < lines.length; li++) {
         var line = lines[li];
         if (line.charCodeAt(line.length - 1) === 13)
            line = line.slice(0, -1);
         if (line.length === 0 || /^\s*$/.test(line))
            continue;
         stats.rows++;
         var f = splitCsvLine(line);
         var type = fieldAt(f, col.Type);
         if (!NGCIC_TYPES.hasOwnProperty(type))
            continue;
         stats.typed++;
         var maj = numOrNull(fieldAt(f, col.diameter));
         if (maj === null || !(maj > 0)) {
            stats.noDiameter++;
            continue;
         }
         var ra = numOrNull(fieldAt(f, col.alpha));
         var dec = numOrNull(fieldAt(f, col.delta));
         if (ra === null || dec === null) {
            stats.noPosition++;
            continue;
         }
         if (cone !== null && !coneContains(cone, ra, dec)) {
            stats.outsideCone++;
            continue;
         }
         stats.passed++;
         stats.byType[type] = (stats.byType[type] || 0) + 1;

         var ratio = numOrNull(fieldAt(f, col.axisRatio));
         var pa = numOrNull(fieldAt(f, col.posAngle));
         if (pa === null)
            stats.withoutPa++;
         else if (ratio === null)
            stats.withPaNoRatio++;
         else
            stats.withRatioAndPa++;

         var pgc = parsePgc(fieldAt(f, col.PGC));
         var name = fieldAt(f, col.id);
         if (pgc === null)
            stats.noPgc++;
         else if (byPgc.hasOwnProperty(pgc)) {
            objects[byPgc[pgc]].name += "/" + name;
            namesByPgc[pgc].push(name);
            continue;
         }

         objects.push({
            ra: ra,
            dec: dec,
            maj: maj,
            min: (ratio !== null && ratio > 1) ? maj / ratio : maj,
            pa: pa,
            mag: numOrNull(fieldAt(f, col.magnitude)),
            name: name,
            pgc: pgc,
            source: "ngcic",
            type: type
         });
         if (pgc !== null) {
            byPgc[pgc] = objects.length - 1;
            namesByPgc[pgc] = [name];
            pgcOrder.push(pgc);
         }
      }

      for (var g = 0; g < pgcOrder.length; g++)
         if (namesByPgc[pgcOrder[g]].length > 1)
            stats.collapsedGroups.push({ pgc: pgcOrder[g], names: namesByPgc[pgcOrder[g]].slice() });
      stats.objects = objects.length;
      return { objects: objects, stats: stats };
   }

   // ---------------------------------------------------------------- merge

   function compareObjects(a, b) {
      if (a.ra !== b.ra)
         return a.ra < b.ra ? -1 : 1;
      if (a.dec !== b.dec)
         return a.dec < b.dec ? -1 : 1;
      return a.name < b.name ? -1 : (a.name > b.name ? 1 : 0);
   }

   function mergeCatalogs(ngcic, extra, overrides) {
      var p = params(overrides);
      var i, j, k;
      var src = {};
      for (k = 0; k < EXTRA_SOURCES.length; k++)
         src[EXTRA_SOURCES[k]] = { input: 0, kept: 0, droppedByPgc: 0, droppedByPosition: 0 };
      for (j = 0; j < extra.length; j++) {
         var e0 = extra[j];
         if (!e0 || !src.hasOwnProperty(e0.source))
            throw new Error("mergeCatalogs: extra record " + j + " has source '" + (e0 ? e0.source : e0) +
               "' (expected \"pgc\" or \"sga\")");
         src[e0.source].input++;
      }

      // (a) ngcic records win: the PGC number ...
      var pgcSet = {};
      for (i = 0; i < ngcic.length; i++)
         if (ngcic[i].pgc !== null && ngcic[i].pgc !== undefined)
            pgcSet[ngcic[i].pgc] = true;
      var alive = [];
      var removedByPgc = 0;
      for (j = 0; j < extra.length; j++) {
         var s = extra[j];
         var dup = s.pgc !== null && s.pgc !== undefined && pgcSet.hasOwnProperty(s.pgc);
         alive.push(!dup);
         if (dup) {
            removedByPgc++;
            src[s.source].droppedByPgc++;
         }
      }

      // ... and, for an ngcic record without PGC, the nearest extra record of a similar size
      var radiusDeg = p.MERGE_RADIUS_ARCSEC / 3600;
      var positional = [];
      for (i = 0; i < ngcic.length; i++) {
         var o = ngcic[i];
         if (o.pgc !== null && o.pgc !== undefined)
            continue;
         var best = -1, bestSep = Infinity, bestRatio = 0;
         for (j = 0; j < extra.length; j++) {
            if (!alive[j])
               continue;
            var c = extra[j];
            if (Math.abs(c.dec - o.dec) > radiusDeg)
               continue;
            var sep = separationDeg(o.ra, o.dec, c.ra, c.dec);
            if (sep > radiusDeg)
               continue;
            if (!(o.maj > 0 && c.maj > 0))
               continue;
            var ratio = Math.max(o.maj, c.maj) / Math.min(o.maj, c.maj);
            if (!(ratio <= p.MERGE_DIAMETER_FACTOR))
               continue;
            if (sep < bestSep) {
               best = j;
               bestSep = sep;
               bestRatio = ratio;
            }
         }
         if (best >= 0) {
            alive[best] = false;
            src[extra[best].source].droppedByPosition++;
            positional.push({
               name: o.name, matched: extra[best].name, pgc: extra[best].pgc,
               sepArcsec: bestSep * 3600, diameterRatio: bestRatio
            });
         }
      }

      // (b) the extra records in order: dropped when a record already kept (ngcic or extra) lies within
      // MERGE_EXTRA_RADIUS_ARCSEC (two catalogs' entries of one galaxy). Kept records are bucketed by
      // declination in bands of that radius, so only three bands are searched.
      var rx = p.MERGE_EXTRA_RADIUS_ARCSEC > 0 ? p.MERGE_EXTRA_RADIUS_ARCSEC / 3600 : 0;
      var bands = {}, nearKept = 0;
      var addKept = function (r) {
         if (rx > 0 && isFinite(r.ra) && isFinite(r.dec)) {
            var b = Math.floor((r.dec + 90) / rx);
            (bands[b] || (bands[b] = [])).push(r);
         }
      };
      var nearAny = function (r) {
         if (!(rx > 0) || !isFinite(r.ra) || !isFinite(r.dec))
            return false;
         var b = Math.floor((r.dec + 90) / rx);
         for (var d = -1; d <= 1; d++) {
            var list = bands[b + d];
            if (!list)
               continue;
            for (var m = 0; m < list.length; m++)
               if (separationDeg(r.ra, r.dec, list[m].ra, list[m].dec) <= rx)
                  return true;
         }
         return false;
      };
      for (i = 0; i < ngcic.length; i++)
         addKept(ngcic[i]);
      var out = ngcic.slice();
      for (j = 0; j < extra.length; j++) {
         if (!alive[j])
            continue;
         var x = extra[j];
         if (nearAny(x)) {
            nearKept++;
            src[x.source].droppedByPosition++;
            continue;
         }
         out.push(x);
         src[x.source].kept++;
         addKept(x);
      }
      out.sort(compareObjects);
      var output = { ngcic: ngcic.length };
      for (k = 0; k < EXTRA_SOURCES.length; k++)
         output[EXTRA_SOURCES[k]] = src[EXTRA_SOURCES[k]].kept;
      return {
         objects: out,
         stats: {
            input: { ngcic: ngcic.length, extra: extra.length },
            output: output,
            sources: src,
            removedByPgc: removedByPgc,
            removedByPosition: positional.length + nearKept,
            nearKept: nearKept,
            total: out.length,
            positional: positional
         }
      };
   }

   // ---------------------------------------------------------------- geometry

   function validPoint(pt) {
      return pt !== null && pt !== undefined && isFinite(pt.x) && isFinite(pt.y);
   }

   function geometryWith(o, toPixel, p) {
      if (!(o.maj > 0) || !isFinite(o.ra) || !isFinite(o.dec))
         return null;
      var c = toPixel(o.ra, o.dec);
      if (!validPoint(c))
         return null;
      var S = p.EXTENT_SAFETY, floor = p.MIN_RADIUS_PX;
      var ellipse = o.pa !== null && o.pa !== undefined && o.min > 0 && o.min < o.maj;
      var e1, p1;
      if (ellipse) {
         e1 = offsetSky(o.ra, o.dec, o.pa, o.maj / 2);
         p1 = toPixel(e1.ra, e1.dec);
         var e2 = offsetSky(o.ra, o.dec, o.pa + 90, o.min / 2);
         var p2 = toPixel(e2.ra, e2.dec);
         if (!validPoint(p1) || !validPoint(p2))
            return null;
         var dx = p1.x - c.x, dy = p1.y - c.y;
         var a = Math.sqrt(dx * dx + dy * dy) * S;
         var b = Math.sqrt((p2.x - c.x) * (p2.x - c.x) + (p2.y - c.y) * (p2.y - c.y)) * S;
         b = Math.max(b, floor);
         a = Math.max(a, b);
         var th = Math.atan2(dy, dx) * R2D;
         th = th % 180;
         if (th < 0)
            th += 180;
         return {
            shape: "ellipse", x: c.x, y: c.y, a_px: a, b_px: b, theta_deg: th,
            majorEnd: { x: p1.x, y: p1.y }, minorEnd: { x: p2.x, y: p2.y }
         };
      }
      e1 = offsetSky(o.ra, o.dec, 0, o.maj / 2);
      p1 = toPixel(e1.ra, e1.dec);
      if (!validPoint(p1))
         return null;
      var r = Math.sqrt((p1.x - c.x) * (p1.x - c.x) + (p1.y - c.y) * (p1.y - c.y)) * S;
      r = Math.max(r, floor);
      return {
         shape: "circle", x: c.x, y: c.y, a_px: r, b_px: r, theta_deg: 0,
         majorEnd: { x: p1.x, y: p1.y }, minorEnd: null
      };
   }

   function objectGeometry(obj, toPixel, overrides) {
      return geometryWith(obj, toPixel, params(overrides));
   }

   // ---------------------------------------------------------------- raster

   // Draws one object into mask (per-pixel max). Returns false when its
   // window does not intersect the frame.
   function drawObject(mask, width, height, g, feather) {
      var a = g.a_px, b = g.b_px;
      var band = Math.max(feather, 1 / b);
      var outer = 1 + band / 2;
      var th = g.theta_deg * D2R, ct = Math.cos(th), st = Math.sin(th);
      var hx = outer * Math.sqrt(a * a * ct * ct + b * b * st * st);
      var hy = outer * Math.sqrt(a * a * st * st + b * b * ct * ct);
      var i0 = Math.max(0, Math.ceil(g.x - hx - 0.5));
      var i1 = Math.min(width - 1, Math.floor(g.x + hx - 0.5));
      var j0 = Math.max(0, Math.ceil(g.y - hy - 0.5));
      var j1 = Math.min(height - 1, Math.floor(g.y + hy - 0.5));
      if (i0 > i1 || j0 > j1)
         return false;
      var ia = 1 / a, ib = 1 / b, ibd = 1 / band;
      for (var j = j0; j <= j1; j++) {
         var dy = j + 0.5 - g.y;
         var rowBase = j * width;
         for (var i = i0; i <= i1; i++) {
            var dx = i + 0.5 - g.x;
            var u = (dx * ct + dy * st) * ia;
            var v = (dy * ct - dx * st) * ib;
            var t = (outer - Math.sqrt(u * u + v * v)) * ibd;
            if (t <= 0)
               continue;
            var m = t >= 1 ? 1 : t * t * (3 - 2 * t);
            if (m > mask[rowBase + i])
               mask[rowBase + i] = m;
         }
      }
      return true;
   }

   function renderMask(objects, toPixel, width, height, overrides) {
      var p = params(overrides);
      if (!(width > 0 && height > 0 && Math.floor(width) === width && Math.floor(height) === height))
         throw new Error("renderMask: bad frame size " + width + "x" + height);
      if (typeof toPixel !== "function")
         throw new Error("renderMask: toPixel must be a function");
      var mask = new Float32Array(width * height);
      var rows = [];
      var stats = {
         input: objects.length, drawn: 0, skippedLarge: 0, skippedOffFrame: 0,
         skippedUnprojectable: 0, skippedInvalid: 0, drawnBySource: {},
         pixelsAtLeastHalf: 0, fraction: 0, width: width, height: height
      };
      var cut = p.MAX_PROTECT_ARCMIN;
      for (var k = 0; k < objects.length; k++) {
         var o = objects[k];
         if (!(o.maj > 0) || !isFinite(o.ra) || !isFinite(o.dec)) {
            stats.skippedInvalid++;
            continue;
         }
         if (cut !== null && o.maj > cut) {
            stats.skippedLarge++;
            continue;
         }
         var g = geometryWith(o, toPixel, p);
         if (g === null) {
            stats.skippedUnprojectable++;
            continue;
         }
         if (!drawObject(mask, width, height, g, p.FEATHER)) {
            stats.skippedOffFrame++;
            continue;
         }
         stats.drawn++;
         stats.drawnBySource[o.source] = (stats.drawnBySource[o.source] || 0) + 1;
         rows.push({
            name: o.name, pgc: o.pgc, source: o.source, ra: o.ra, dec: o.dec,
            maj: o.maj, min: o.min, pa: o.pa, shape: g.shape,
            x: g.x, y: g.y, a_px: g.a_px, b_px: g.b_px, theta_deg: g.theta_deg,
            axisRatio: o.min > 0 ? o.maj / o.min : null
         });
      }
      var cnt = 0;
      for (var q = 0, nPix = mask.length; q < nPix; q++)
         if (mask[q] >= 0.5)
            cnt++;
      stats.pixelsAtLeastHalf = cnt;
      stats.fraction = cnt / mask.length;
      return { mask: mask, rows: rows, stats: stats };
   }

   // ---------------------------------------------------------------- restore

   var RESTORE_DEFAULTS = {
      SEED_MIN_SIGMA: 5,
      THRESHOLD_SIGMA: 1,
      HMIN_SIGMA: 3,
      SEED_RADIUS_FACTOR: 0.5,
      SEED_RADIUS_MIN_PX: 4,
      SEED_RADIUS_MAX_PX: 10,
      WINDOW_FACTOR: 4,
      WINDOW_PAD_PX: 30,
      WINDOW_MIN_PX: 30,
      WINDOW_MAX_PX: 400,
      WINDOW_REGROW: 1,
      FOOTPRINT_BOX_R: 2,
      FOOTPRINT_SIGMA: 0.02,
      GROW_MIN_PX: 20,
      GROW_FACTOR: 3,
      GROW_OTHER_FACTOR: 1.5,
      NEIGHBOUR_GUARD_PX: 6,
      NEIGHBOUR_MARGIN_SIGMA: 1,
      CAP_RESIDUAL_SIGMA: 3,
      DILATE_OTHER_LABELS: 0,
      STAR_RING_SIGMA: 1,
      STAR_R_MIN_PX: 2,
      STAR_R_MAX_PX: 50,
      STAR_BIN_MAG: 0.5,
      STAR_BIN_MIN_STARS: 5,
      STAR_BIN_QUANTILE: 0.75,
      STAR_MATCH_PX: 2.5,
      STAR_DETECT_SIGMA: 5,
      STAR_ANNULUS_PX: 2,
      STAR_KEEP_FACTOR: 1.25,
      DIFFUSE_STAR_FACTOR: 1.5,
      DIFFUSE_OPEN_PX: 12,
      DIFFUSE_BRIGHT_RCUT_PX: 10,
      DIFFUSE_BRIGHT_FACTOR: 2,
      DIFFUSE_MIN_SIGMA: 0.05,
      DIFFUSE_EXTENT_MAX: 6,
      DIFFUSE_EXTENT_SIGMA: 0.2,
      DIFFUSE_EXTENT_MARGIN: 1.15,
      DIFFUSE_EXTENT_CAP_PX: 400,
      DIFFUSE_LEVEL_CAP: 0,
      DIFFUSE_MIN_VALID: 0.1,
      INVERSE_OPEN_PX: 6,
      INVERSE_E0: 0.1,
      INVERSE_E1: 0.3,
      INVERSE_E_FROM_OPENING: 0,
      INVERSE_RECONSTRUCT: 1,
      INVERSE_W_DILATE_PX: 1,
      INVERSE_S_STEP: 0.01,
      INVERSE_TWO_STAGE: 0,
      INVERSE_DISC_FILL: 1,
      INVERSE_DISC_RING_PX: 3,
      INVERSE_DISC_SECTORS: 32,
      INVERSE_DOME_FILL: 1,
      INVERSE_DOME_MAX_PX: 3000,
      INVERSE_DOME_RING_PX: 2,
      INVERSE_FLOOR: 1,
      INVERSE_LIST_MIN_RCUT_PX: 8
   };

   var MAD_TO_SIGMA = 1.4826;
   var NOISE_SAMPLE_STEP = 7;
   var NEIGHBOURS_MAX = 16;
   var STARS_PER_ROW_MAX = 8;
   var STAR_GRID_CELL = 64;

   function restoreParams(overrides) {
      var p = mergeDefaults(RESTORE_DEFAULTS, overrides);
      for (var k in p)
         if (typeof p[k] !== "number" || !isFinite(p[k]) || p[k] < 0)
            throw new Error("StarshieldCore: restore parameter '" + k + "' must be a finite number >= 0, got " + p[k]);
      if (p.WINDOW_MIN_PX > p.WINDOW_MAX_PX)
         throw new Error("StarshieldCore: WINDOW_MIN_PX > WINDOW_MAX_PX");
      if (p.SEED_RADIUS_MIN_PX > p.SEED_RADIUS_MAX_PX)
         throw new Error("StarshieldCore: SEED_RADIUS_MIN_PX > SEED_RADIUS_MAX_PX");
      if (p.STAR_R_MIN_PX > p.STAR_R_MAX_PX)
         throw new Error("StarshieldCore: STAR_R_MIN_PX > STAR_R_MAX_PX");
      if (!(p.STAR_BIN_MAG > 0))
         throw new Error("StarshieldCore: STAR_BIN_MAG must be > 0");
      if (p.STAR_BIN_QUANTILE > 1)
         throw new Error("StarshieldCore: STAR_BIN_QUANTILE must be <= 1");
      if (!(p.STAR_BIN_MIN_STARS >= 1))
         throw new Error("StarshieldCore: STAR_BIN_MIN_STARS must be >= 1");
      if (Math.floor(p.FOOTPRINT_BOX_R) !== p.FOOTPRINT_BOX_R)
         throw new Error("StarshieldCore: FOOTPRINT_BOX_R must be an integer");
      if (p.DILATE_OTHER_LABELS !== 0 && p.DILATE_OTHER_LABELS !== 1)
         throw new Error("StarshieldCore: DILATE_OTHER_LABELS must be 0 or 1");
      if (p.WINDOW_REGROW !== 0 && p.WINDOW_REGROW !== 1)
         throw new Error("StarshieldCore: WINDOW_REGROW must be 0 or 1");
      if (Math.floor(p.DIFFUSE_OPEN_PX) !== p.DIFFUSE_OPEN_PX)
         throw new Error("StarshieldCore: DIFFUSE_OPEN_PX must be an integer");
      if (p.DIFFUSE_LEVEL_CAP !== 0 && p.DIFFUSE_LEVEL_CAP !== 1)
         throw new Error("StarshieldCore: DIFFUSE_LEVEL_CAP must be 0 or 1");
      if (p.DIFFUSE_MIN_VALID > 1)
         throw new Error("StarshieldCore: DIFFUSE_MIN_VALID must be <= 1");
      if (Math.floor(p.INVERSE_OPEN_PX) !== p.INVERSE_OPEN_PX || p.INVERSE_OPEN_PX < 1)
         throw new Error("StarshieldCore: INVERSE_OPEN_PX must be an integer >= 1");
      if (!(p.INVERSE_E1 > p.INVERSE_E0))
         throw new Error("StarshieldCore: INVERSE_E1 must be > INVERSE_E0");
      if (p.INVERSE_E_FROM_OPENING !== 0 && p.INVERSE_E_FROM_OPENING !== 1)
         throw new Error("StarshieldCore: INVERSE_E_FROM_OPENING must be 0 or 1");
      if (p.INVERSE_RECONSTRUCT !== 0 && p.INVERSE_RECONSTRUCT !== 1)
         throw new Error("StarshieldCore: INVERSE_RECONSTRUCT must be 0 or 1");
      if (Math.floor(p.INVERSE_W_DILATE_PX) !== p.INVERSE_W_DILATE_PX)
         throw new Error("StarshieldCore: INVERSE_W_DILATE_PX must be an integer");
      if (p.INVERSE_TWO_STAGE !== 0 && p.INVERSE_TWO_STAGE !== 1)
         throw new Error("StarshieldCore: INVERSE_TWO_STAGE must be 0 or 1");
      if (p.INVERSE_DISC_FILL !== 0 && p.INVERSE_DISC_FILL !== 1)
         throw new Error("StarshieldCore: INVERSE_DISC_FILL must be 0 or 1");
      if (!(p.INVERSE_DISC_RING_PX > 0))
         throw new Error("StarshieldCore: INVERSE_DISC_RING_PX must be > 0");
      if (Math.floor(p.INVERSE_DISC_SECTORS) !== p.INVERSE_DISC_SECTORS || p.INVERSE_DISC_SECTORS < 1)
         throw new Error("StarshieldCore: INVERSE_DISC_SECTORS must be an integer >= 1");
      if (p.INVERSE_DOME_FILL !== 0 && p.INVERSE_DOME_FILL !== 1)
         throw new Error("StarshieldCore: INVERSE_DOME_FILL must be 0 or 1");
      if (Math.floor(p.INVERSE_DOME_RING_PX) !== p.INVERSE_DOME_RING_PX || p.INVERSE_DOME_RING_PX < 1)
         throw new Error("StarshieldCore: INVERSE_DOME_RING_PX must be an integer >= 1");
      if (p.INVERSE_FLOOR !== 0 && p.INVERSE_FLOOR !== 1)
         throw new Error("StarshieldCore: INVERSE_FLOOR must be 0 or 1");
      return p;
   }

   function clampTo(v, lo, hi) {
      return v < lo ? lo : (v > hi ? hi : v);
   }

   function checkFrame(fn, width, height) {
      if (!(width > 0 && height > 0 && Math.floor(width) === width && Math.floor(height) === height))
         throw new Error(fn + ": bad frame size " + width + "x" + height);
   }

   function checkPixels(fn, what, arr, n) {
      if (!arr || typeof arr.length !== "number" || arr.length !== n)
         throw new Error(fn + ": " + what + " must hold " + n + " samples, got " + (arr ? arr.length : arr));
   }

   function medianOfSorted(a, m) {
      if (m === 0)
         return NaN;
      var h = m >> 1;
      return (m & 1) ? a[h] : (a[h - 1] + a[h]) / 2;
   }

   // Median of a[0 .. n - 1] (no NaN) by quickselect, reordering a; the same value
   // as medianOfSorted on the sorted values, in linear expected time.
   function selectMedian(a, n) {
      if (n === 0)
         return NaN;
      var h = n >> 1, lo = 0, hi = n - 1;
      while (hi > lo) {
         var x0 = a[lo], x1 = a[(lo + hi) >> 1], x2 = a[hi];
         var pv = x0 < x1 ? (x1 < x2 ? x1 : (x0 < x2 ? x2 : x0)) : (x0 < x2 ? x0 : (x1 < x2 ? x2 : x1));
         var i = lo, j = hi;
         while (i <= j) {
            while (a[i] < pv)
               i++;
            while (a[j] > pv)
               j--;
            if (i <= j) {
               var tv = a[i];
               a[i] = a[j];
               a[j] = tv;
               i++;
               j--;
            }
         }
         if (h <= j)
            hi = j;
         else if (h >= i)
            lo = i;
         else
            break;
      }
      if (n & 1)
         return a[h];
      var below = -Infinity;
      for (var k = 0; k < h; k++)
         if (a[k] > below)
            below = a[k];
      return (below + a[h]) / 2;
   }

   // Median and 1.4826 * MAD of the finite samples on a sparse grid:
   // pixels (i, j) with i % step === 0 and j % step === 0.
   function noiseSigma(data, width, height, step) {
      checkFrame("noiseSigma", width, height);
      checkPixels("noiseSigma", "data", data, width * height);
      if (step === undefined || step === null)
         step = NOISE_SAMPLE_STEP;
      if (!(step >= 1 && Math.floor(step) === step))
         throw new Error("noiseSigma: step must be an integer >= 1, got " + step);
      var a = new Float64Array(Math.ceil(width / step) * Math.ceil(height / step));
      var m = 0, i, j;
      for (j = 0; j < height; j += step) {
         var base = j * width;
         for (i = 0; i < width; i += step) {
            var v = data[base + i];
            if (isFinite(v))
               a[m++] = v;
         }
      }
      var used = a.subarray(0, m);
      used.sort();
      var med = medianOfSorted(used, m);
      for (i = 0; i < m; i++)
         used[i] = Math.abs(used[i] - med);
      used.sort();
      var mad = medianOfSorted(used, m);
      return { median: med, mad: mad, sigma: MAD_TO_SIGMA * mad, samples: m, step: step };
   }

   function findRoot(parent, a) {
      while (parent[a] !== a) {
         parent[a] = parent[parent[a]];
         a = parent[a];
      }
      return a;
   }

   // Window buffers sized once per call for the largest possible window;
   // extMax > 0 adds the skirt-growth buffers (window grown by the footprint box).
   function makeRestoreScratch(winMax, canvasMax, extMax) {
      var z = {
         d: new Float64Array(winMax),     // S on the window, then horizontal 3-sums
         s: new Float64Array(winMax),     // smoothed S
         order: new Uint32Array(winMax),  // pixels above T, visiting order
         label: new Int32Array(winMax),   // 0 = unlabelled
         parent: new Int32Array(winMax + 1),
         peak: new Float64Array(winMax + 1),     // per label: highest value (valid for roots)
         peakAt: new Int32Array(winMax + 1),     // per label: window index of that value
         count: new Int32Array(winMax + 1),      // per root: pixels, filled for restored objects
         saddle: new Float64Array(winMax + 1),   // per root: contact level with the region
         stamp: new Int32Array(winMax + 1),      // per root: object number + 1 when touching
         roots: new Int32Array(8),
         ca: new Uint8Array(canvasMax),
         cb: new Uint8Array(canvasMax),
         pre: new Int32Array(winMax),     // region pixels before growth
         attempt: 0,                       // window attempts so far (stamps of stamp / slStamp)
         slStamp: new Int32Array(winMax + 1), // per label: star test done in attempt number
         slFlag: new Uint8Array(winMax + 1),  // per label: 1 = star label
         gstamp: 0
      };
      if (extMax > 0) {
         z.F = new Uint8Array(winMax);     // footprint
         z.fa = new Float64Array(extMax);  // |S| on the window + box margin
         z.fh = new Float64Array(extMax);  // horizontal box sums
         z.gmark = new Int32Array(winMax);
         z.gfr = new Int32Array(winMax);
         z.gnx = new Int32Array(winMax);
         z.gnl = new Int32Array(winMax);
         z.glim = new Int32Array(winMax + 1);  // per label: growth step limit
      }
      return z;
   }

   // s = 3x3 box mean of (original - starless) over the window, replicating the
   // window's own edge pixels.
   function smoothWindow(original, starless, width, x0, y0, ww, wh, z) {
      var d = z.d, s = z.s, ii, jj, q;
      for (jj = 0; jj < wh; jj++) {
         var g = (y0 + jj) * width + x0;
         q = jj * ww;
         for (ii = 0; ii < ww; ii++)
            d[q + ii] = original[g + ii] - starless[g + ii];
      }
      // vertical 3-sums into s
      for (jj = 0; jj < wh; jj++) {
         var up = (jj > 0 ? jj - 1 : 0) * ww, mid = jj * ww, dn = (jj < wh - 1 ? jj + 1 : wh - 1) * ww;
         for (ii = 0; ii < ww; ii++)
            s[mid + ii] = d[up + ii] + d[mid + ii] + d[dn + ii];
      }
      // horizontal 3-sums of those, back into d, then / 9 into s
      for (jj = 0; jj < wh; jj++) {
         q = jj * ww;
         for (ii = 0; ii < ww; ii++) {
            var l = ii > 0 ? ii - 1 : 0, r = ii < ww - 1 ? ii + 1 : ww - 1;
            d[q + ii] = s[q + l] + s[q + ii] + s[q + r];
         }
      }
      for (q = 0, jj = ww * wh; q < jj; q++)
         s[q] = d[q] / 9;
   }

   // Watershed of {s > thr} with prominence merging (rule in the header comment);
   // returns the number of labels created. label[] holds raw labels, parent[]
   // the union-find forest, peak[] / peakAt[] the highest value of a label and
   // its window index (valid for roots).
   function segmentWindow(ww, wh, thr, hmin, z) {
      var s = z.s, order = z.order, label = z.label, parent = z.parent;
      var peak = z.peak, peakAt = z.peakAt, roots = z.roots;
      var nW = ww * wh, m = 0, q;
      for (q = 0; q < nW; q++) {
         label[q] = 0;
         if (s[q] > thr)
            order[m++] = q;
      }
      var ord = order.subarray(0, m);
      ord.sort(function (a, b) {
         var dv = s[b] - s[a];
         return dv !== 0 ? (dv > 0 ? 1 : -1) : a - b;
      });
      var nl = 0;
      for (var t = 0; t < m; t++) {
         q = ord[t];
         var v = s[q];
         var ii = q % ww, jj = (q - ii) / ww;
         var jlo = jj > 0 ? -1 : 0, jhi = jj < wh - 1 ? 1 : 0;
         var ilo = ii > 0 ? -1 : 0, ihi = ii < ww - 1 ? 1 : 0;
         var nr = 0, up = -1, upV = -Infinity, u;
         for (var dj = jlo; dj <= jhi; dj++) {
            var rq = q + dj * ww;
            for (var di = ilo; di <= ihi; di++) {
               var nq = rq + di, l = label[nq];
               if (l === 0)
                  continue;
               // neighbours come in ascending index: strict > keeps the lowest
               // index among equal values
               if (s[nq] > upV) {
                  upV = s[nq];
                  up = nq;
               }
               var r = findRoot(parent, l);
               for (u = 0; u < nr; u++)
                  if (roots[u] === r)
                     break;
               if (u === nr)
                  roots[nr++] = r;
            }
         }
         if (nr === 0) {
            nl++;
            parent[nl] = nl;
            peak[nl] = v;
            peakAt[nl] = q;
            label[q] = nl;
            continue;
         }
         // merge: every neighbouring label with peak - v < HMIN goes into the
         // deepest neighbouring label (highest peak; ties: the older label)
         var deep = roots[0];
         for (u = 1; u < nr; u++) {
            var c = roots[u];
            if (peak[c] > peak[deep] || (peak[c] === peak[deep] && c < deep))
               deep = c;
         }
         for (u = 0; u < nr; u++)
            if (roots[u] !== deep && peak[roots[u]] - v < hmin)
               parent[roots[u]] = deep;
         // assignment: the label of the highest labelled neighbour (steepest ascent)
         label[q] = findRoot(parent, label[up]);
      }
      return nl;
   }

   // Other labels 8-adjacent to the region (label[] must hold roots). Fills
   // z.saddle[root] with the contact level: the max over adjacent (region
   // pixel, label pixel) pairs of the lower of the two values. Returns the
   // roots sorted by peak, highest first (ties: lower peak index).
   function touchingLabels(ww, wh, rb, seedRoot, mark, z) {
      var s = z.s, label = z.label, peak = z.peak, peakAt = z.peakAt;
      var saddle = z.saddle, stamp = z.stamp, out = [];
      for (var jj = rb.y0; jj <= rb.y1; jj++) {
         var j0 = jj > 0 ? jj - 1 : 0, j1 = jj < wh - 1 ? jj + 1 : wh - 1;
         for (var ii = rb.x0; ii <= rb.x1; ii++) {
            var q = jj * ww + ii;
            if (label[q] !== seedRoot)
               continue;
            var v = s[q];
            var i0 = ii > 0 ? ii - 1 : 0, i1 = ii < ww - 1 ? ii + 1 : ww - 1;
            for (var nj = j0; nj <= j1; nj++)
               for (var ni = i0; ni <= i1; ni++) {
                  var nq = nj * ww + ni, l = label[nq];
                  if (l === 0 || l === seedRoot)
                     continue;
                  var lev = s[nq] < v ? s[nq] : v;
                  if (stamp[l] !== mark) {
                     stamp[l] = mark;
                     saddle[l] = lev;
                     out.push(l);
                  } else if (lev > saddle[l])
                     saddle[l] = lev;
               }
         }
      }
      out.sort(function (a, b) {
         return peak[a] !== peak[b] ? (peak[b] > peak[a] ? 1 : -1) : peakAt[a] - peakAt[b];
      });
      return out;
   }

   // Footprint of StarNet's changes on the window: z.F[q] = 1 where the
   // (2B+1)^2 box mean of |S| exceeds lim. The box takes true frame pixels
   // (also outside the window); at frame edges it is clipped and the mean is
   // over the pixels inside.
   function footprintWindow(original, starless, width, height, x0, y0, ww, wh, B, lim, z) {
      var ex0 = Math.max(0, x0 - B), ex1 = Math.min(width - 1, x0 + ww - 1 + B);
      var ey0 = Math.max(0, y0 - B), ey1 = Math.min(height - 1, y0 + wh - 1 + B);
      var ew = ex1 - ex0 + 1, eh = ey1 - ey0 + 1, a = z.fa, hs = z.fh, F = z.F;
      var i, j, c, ii, jj, sum;
      for (j = 0; j < eh; j++) {
         var g = (ey0 + j) * width + ex0, row = j * ew;
         for (i = 0; i < ew; i++)
            a[row + i] = Math.abs(original[g + i] - starless[g + i]);
      }
      for (j = 0; j < eh; j++)
         for (ii = 0; ii < ww; ii++) {
            var ca = Math.max(ex0, x0 + ii - B) - ex0, cb = Math.min(ex1, x0 + ii + B) - ex0;
            sum = 0;
            for (c = ca; c <= cb; c++)
               sum += a[j * ew + c];
            hs[j * ww + ii] = sum;
         }
      for (jj = 0; jj < wh; jj++) {
         var ra = Math.max(ey0, y0 + jj - B) - ey0, rbb = Math.min(ey1, y0 + jj + B) - ey0;
         for (ii = 0; ii < ww; ii++) {
            var ncol = Math.min(ex1, x0 + ii + B) - Math.max(ex0, x0 + ii - B) + 1;
            sum = 0;
            for (var r = ra; r <= rbb; r++)
               sum += hs[r * ww + ii];
            F[jj * ww + ii] = sum / (ncol * (rbb - ra + 1)) > lim ? 1 : 0;
         }
      }
   }

   function freeNeighbour(q, ww, wh, label, F) {
      var ii = q % ww, jj = (q - ii) / ww;
      for (var dj = jj > 0 ? -1 : 0, dje = jj < wh - 1 ? 1 : 0; dj <= dje; dj++)
         for (var di = ii > 0 ? -1 : 0, die = ii < ww - 1 ? 1 : 0; di <= die; di++) {
            var n = q + dj * ww + di;
            if (label[n] === 0 && F[n] === 1)
               return true;
         }
      return false;
   }

   // Skirt growth: every label of the window (label[] holds roots) grows into
   // unlabelled footprint pixels, one 8-connected ring per step, all labels at
   // once. Step limits: the seed's label maxSteps, every other label
   // floor(growFactor * its pre-growth equivalent radius) (z.count), never more
   // than maxSteps. A pixel reached in a step joins the label of its highest-s
   // neighbour labelled before that step among the labels still growing (ties:
   // lower label). Returns { steps (of the seed's label), capped }: capped = the
   // seed's label still touched a free footprint pixel when its limit stopped it.
   function growLabels(ww, wh, maxSteps, seedRoot, growFactor, nl0, z) {
      var label = z.label, s = z.s, F = z.F, mark = z.gmark, fr = z.gfr, nx = z.gnx, nl = z.gnl, lim = z.glim;
      var nW = ww * wh, nf = 0, q, t, steps = 0, seedSteps = 0;
      for (var lb = 1; lb <= nl0; lb++)
         lim[lb] = Math.min(maxSteps, Math.floor(growFactor * Math.sqrt(z.count[lb] / Math.PI)));
      lim[seedRoot] = maxSteps;
      for (q = 0; q < nW; q++)
         if (label[q] !== 0 && lim[label[q]] > 0 && freeNeighbour(q, ww, wh, label, F))
            fr[nf++] = q;
      while (steps < maxSteps && nf > 0) {
         var stamp = ++z.gstamp, nc = 0, step = steps + 1;
         for (t = 0; t < nf; t++) {
            q = fr[t];
            if (lim[label[q]] < step)
               continue;
            var ii = q % ww, jj = (q - ii) / ww;
            for (var dj = jj > 0 ? -1 : 0, dje = jj < wh - 1 ? 1 : 0; dj <= dje; dj++)
               for (var di = ii > 0 ? -1 : 0, die = ii < ww - 1 ? 1 : 0; di <= die; di++) {
                  var n = q + dj * ww + di;
                  if (label[n] === 0 && F[n] === 1 && mark[n] !== stamp) {
                     mark[n] = stamp;
                     nx[nc++] = n;
                  }
               }
         }
         if (nc === 0)
            break;
         for (t = 0; t < nc; t++) {
            var p = nx[t], pi = p % ww, pj = (p - pi) / ww, bestV = -Infinity, bestL = 0;
            for (var ej = pj > 0 ? -1 : 0, eje = pj < wh - 1 ? 1 : 0; ej <= eje; ej++)
               for (var ei = pi > 0 ? -1 : 0, eie = pi < ww - 1 ? 1 : 0; ei <= eie; ei++) {
                  var m = p + ej * ww + ei, l = label[m];
                  if (l === 0 || lim[l] < step)
                     continue;
                  if (s[m] > bestV || (s[m] === bestV && l < bestL) || bestL === 0) {
                     bestV = s[m];
                     bestL = l;
                  }
               }
            nl[t] = bestL;
         }
         for (t = 0; t < nc; t++) {
            label[nx[t]] = nl[t];
            if (nl[t] === seedRoot)
               seedSteps = step;
         }
         var sw = fr;
         fr = nx;
         nx = sw;
         nf = nc;
         steps++;
      }
      var capped = false;
      if (seedSteps === maxSteps)
         for (t = 0; t < nf && !capped; t++)
            if (label[fr[t]] === seedRoot && freeNeighbour(fr[t], ww, wh, label, F))
               capped = true;
      return { steps: seedSteps, capped: capped };
   }

   // Cap map of one object (layer path): z.capM[q] === mark means window pixel q
   // has the cap level z.capS[q] in smoothed units (minimum of all its caps).
   function setCap(z, q, c, mark) {
      if (z.capM[q] !== mark || c < z.capS[q]) {
         z.capS[q] = c;
         z.capM[q] = mark;
      }
   }

   // Neighbour guard: region pixels (label === seedRoot) within G px (pixel
   // centres) of a pixel of another label are guarded (z.gd = mark). A guarded
   // pixel gets the cap level s(mirror) + margin, mirror = the pixel mirrored
   // through the seed pixel centre, when the mirror is a region pixel that is
   // not guarded itself; otherwise it stays uncapped. Returns the count of
   // capped pixels.
   function guardRegion(ww, wh, rb, seedRoot, seedQ, G, margin, mark, z) {
      var label = z.label, s = z.s, gd = z.gd;
      var R = Math.floor(G), G2 = G * G, list = [], capped = 0;
      var si = seedQ % ww, sj = (seedQ - si) / ww, ii, jj, q;
      for (jj = rb.y0; jj <= rb.y1; jj++)
         for (ii = rb.x0; ii <= rb.x1; ii++) {
            q = jj * ww + ii;
            if (label[q] !== seedRoot)
               continue;
            var near = false;
            for (var dj = -R; dj <= R && !near; dj++) {
               var nj = jj + dj;
               if (nj < 0 || nj >= wh)
                  continue;
               for (var di = -R; di <= R; di++) {
                  var ni = ii + di;
                  if (ni < 0 || ni >= ww || di * di + dj * dj > G2)
                     continue;
                  var l = label[nj * ww + ni];
                  if (l !== 0 && l !== seedRoot) {
                     near = true;
                     break;
                  }
               }
            }
            if (near) {
               gd[q] = mark;
               list.push(q);
            }
         }
      for (var t = 0; t < list.length; t++) {
         q = list[t];
         ii = q % ww;
         jj = (q - ii) / ww;
         var mi = 2 * si - ii, mj = 2 * sj - jj;
         if (mi >= 0 && mj >= 0 && mi < ww && mj < wh) {
            var m = mj * ww + mi;
            if (label[m] === seedRoot && gd[m] !== mark) {
               setCap(z, q, s[m] + margin, mark);
               capped++;
            }
         }
      }
      return capped;
   }

   // Star discs (layer path, stars listed): z.sm[q] = mark for window pixels
   // inside any listed star's disc (d < r_cut). Then every cap star { j, L }
   // caps the window pixels of its disc within the canvas box (grown bbox +- 2):
   // level s(mirror) + margin when the mirror (through the seed pixel centre)
   // is a region pixel, not guarded, not inside any star disc; else L when
   // L < seedMin; else the pixel stays uncapped (the disc sits in a bright
   // body), cp.skipped = true, and L goes only into the test map z.skS / z.skM
   // (used by the "star only" test).
   function starDiscCaps(sc, caps, x0, y0, ww, wh, rb, seedRoot, seedQ, margin, seedMin, mark, z) {
      var label = z.label, s = z.s, gd = z.gd, sm = z.sm, t, j, ii, jj;
      var near = starsInBox(sc, x0 - sc.rMax, y0 - sc.rMax, x0 + ww + sc.rMax, y0 + wh + sc.rMax);
      for (t = 0; t < near.length; t++) {
         j = near[t];
         var rc = sc.rCut[j], sx = sc.x[j], sy = sc.y[j];
         var ja = Math.max(0, Math.floor(sy - rc - 0.5) - y0), jb = Math.min(wh - 1, Math.ceil(sy + rc) - y0);
         var ia = Math.max(0, Math.floor(sx - rc - 0.5) - x0), ib = Math.min(ww - 1, Math.ceil(sx + rc) - x0);
         for (jj = ja; jj <= jb; jj++)
            for (ii = ia; ii <= ib; ii++) {
               var dx = x0 + ii + 0.5 - sx, dy = y0 + jj + 0.5 - sy;
               if (dx * dx + dy * dy < rc * rc)
                  sm[jj * ww + ii] = mark;
            }
      }
      var si = seedQ % ww, sj = (seedQ - si) / ww;
      var bx0 = Math.max(0, rb.x0 - 2), bx1 = Math.min(ww - 1, rb.x1 + 2), by0 = Math.max(0, rb.y0 - 2), by1 = Math.min(wh - 1, rb.y1 + 2);
      for (t = 0; t < caps.length; t++) {
         var cp = caps[t];
         cp.skipped = false;
         for (jj = by0; jj <= by1; jj++)
            for (ii = bx0; ii <= bx1; ii++) {
               var ex = x0 + ii + 0.5 - cp.x, ey = y0 + jj + 0.5 - cp.y;
               if (ex * ex + ey * ey >= cp.r2)
                  continue;
               var q = jj * ww + ii, mi = 2 * si - ii, mj = 2 * sj - jj, usable = false;
               if (mi >= 0 && mj >= 0 && mi < ww && mj < wh) {
                  var m = mj * ww + mi;
                  if (label[m] === seedRoot && gd[m] !== mark && sm[m] !== mark) {
                     setCap(z, q, s[m] + margin, mark);
                     usable = true;
                  }
               }
               if (usable)
                  continue;
               if (cp.L < seedMin)
                  setCap(z, q, cp.L, mark);
               else {
                  cp.skipped = true;
                  if (z.skM[q] !== mark || cp.L < z.skS[q]) {
                     z.skS[q] = cp.L;
                     z.skM[q] = mark;
                  }
               }
            }
      }
   }

   // 3x3 box mean of S at frame pixel (i, j), frame edges replicated (used for
   // canvas pixels outside the object's window).
   function frameSmooth(original, starless, width, height, i, j) {
      var sum = 0;
      for (var dj = -1; dj <= 1; dj++) {
         var jj = Math.min(height - 1, Math.max(0, j + dj));
         for (var di = -1; di <= 1; di++) {
            var g = jj * width + Math.min(width - 1, Math.max(0, i + di));
            sum += original[g] - starless[g];
         }
      }
      return sum / 9;
   }

   // Region 0/1 on a canvas (region bbox + 2 px, clipped to the frame), dilated
   // by one pixel, 3x3 box mean, per-pixel max into weights. Canvas edges are
   // replicated: they are either frame edges or at least 2 px off the region.
   // Region pixels are marked in un (bit 2).
   // lc === null (restoreWeights): weights is the Float32 map. Otherwise
   // (restoreLayer) lc = { layer, wk, original, starless, height, caps, capped,
   // mark, z }: the 3x3 sums go into the Uint8 map wk (per-pixel max; weight =
   // sum / 9) and, where S = original - starless >= 0, the object's value
   // fround(sum / 9) * max(0, S - max(0, s - capS)) goes into layer by per-pixel
   // max; capS = the cap map of the window pixel, or outside the window the
   // smallest L of the cap discs holding the pixel. S < 0 is filled in by the
   // caller from the final weights.
   function paintRegion(weights, un, width, height, x0, y0, ww, wh, rb, seedRoot, z, lc, keepOthers) {
      var label = z.label, ca = z.ca, cb = z.cb;
      var gx0 = Math.max(0, x0 + rb.x0 - 2), gx1 = Math.min(width - 1, x0 + rb.x1 + 2);
      var gy0 = Math.max(0, y0 + rb.y0 - 2), gy1 = Math.min(height - 1, y0 + rb.y1 + 2);
      var cw = gx1 - gx0 + 1, chh = gy1 - gy0 + 1, nC = cw * chh;
      var ii, jj, q, c;
      for (c = 0; c < nC; c++)
         ca[c] = 0;
      for (jj = rb.y0; jj <= rb.y1; jj++) {
         q = jj * ww;
         for (ii = rb.x0; ii <= rb.x1; ii++)
            if (label[q + ii] === seedRoot) {
               ca[(y0 + jj - gy0) * cw + (x0 + ii - gx0)] = 1;
               un[(y0 + jj) * width + x0 + ii] |= 2;
            }
      }
      var row, up, dn, l, r;
      // dilation: horizontal max into cb, vertical max back into ca
      for (jj = 0; jj < chh; jj++) {
         row = jj * cw;
         for (ii = 0; ii < cw; ii++) {
            l = ii > 0 ? ii - 1 : 0;
            r = ii < cw - 1 ? ii + 1 : cw - 1;
            cb[row + ii] = ca[row + l] | ca[row + ii] | ca[row + r];
         }
      }
      for (jj = 0; jj < chh; jj++) {
         row = jj * cw;
         up = (jj > 0 ? jj - 1 : 0) * cw;
         dn = (jj < chh - 1 ? jj + 1 : chh - 1) * cw;
         for (ii = 0; ii < cw; ii++)
            ca[row + ii] = cb[up + ii] | cb[row + ii] | cb[dn + ii];
      }
      // the dilation does not enter pixels owned by other labels of the window
      // (unless DILATE_OTHER_LABELS): region pixels keep 1, those become 0
      if (!keepOthers)
         for (jj = 0; jj < chh; jj++) {
            var lj = gy0 + jj - y0;
            if (lj < 0 || lj >= wh)
               continue;
            for (ii = 0; ii < cw; ii++) {
               var li = gx0 + ii - x0;
               if (li < 0 || li >= ww)
                  continue;
               var ol = label[lj * ww + li];
               if (ol !== 0 && ol !== seedRoot)
                  ca[jj * cw + ii] = 0;
            }
         }
      // box mean: horizontal 3-sums into cb, vertical 3-sums / 9 into weights
      for (jj = 0; jj < chh; jj++) {
         row = jj * cw;
         for (ii = 0; ii < cw; ii++) {
            l = ii > 0 ? ii - 1 : 0;
            r = ii < cw - 1 ? ii + 1 : cw - 1;
            cb[row + ii] = ca[row + l] + ca[row + ii] + ca[row + r];
         }
      }
      var g, sum;
      if (lc === null) {
         for (jj = 0; jj < chh; jj++) {
            row = jj * cw;
            up = (jj > 0 ? jj - 1 : 0) * cw;
            dn = (jj < chh - 1 ? jj + 1 : chh - 1) * cw;
            g = (gy0 + jj) * width + gx0;
            for (ii = 0; ii < cw; ii++) {
               sum = cb[up + ii] + cb[row + ii] + cb[dn + ii];
               if (sum > 0) {
                  var w = sum / 9;
                  if (w > weights[g + ii])
                     weights[g + ii] = w;
               }
            }
         }
         return;
      }
      var layer = lc.layer, wk = lc.wk, caps = lc.caps, mark = lc.mark, capS = z.capS, capM = z.capM, s = z.s;
      for (jj = 0; jj < chh; jj++) {
         row = jj * cw;
         up = (jj > 0 ? jj - 1 : 0) * cw;
         dn = (jj < chh - 1 ? jj + 1 : chh - 1) * cw;
         g = (gy0 + jj) * width + gx0;
         var wj = gy0 + jj - y0;
         for (ii = 0; ii < cw; ii++) {
            sum = cb[up + ii] + cb[row + ii] + cb[dn + ii];
            if (sum === 0)
               continue;
            var gq = g + ii;
            if (sum > wk[gq])
               wk[gq] = sum;
            var S = lc.original[gq] - lc.starless[gq];
            if (!(S >= 0))
               continue;
            if (lc.capped) {
               var wi = gx0 + ii - x0, cl = Infinity, sv = 0;
               if (wi >= 0 && wj >= 0 && wi < ww && wj < wh) {
                  var wq = wj * ww + wi;
                  if (capM[wq] === mark) {
                     cl = capS[wq];
                     sv = s[wq];
                  }
               } else {
                  for (var k = 0; k < caps.length; k++) {
                     var cp = caps[k], ex = gx0 + ii + 0.5 - cp.x, ey = gy0 + jj + 0.5 - cp.y;
                     if (ex * ex + ey * ey < cp.r2 && cp.L < lc.seedMin && cp.L < cl)
                        cl = cp.L;
                  }
                  if (cl < Infinity)
                     sv = frameSmooth(lc.original, lc.starless, width, lc.height, gx0 + ii, gy0 + jj);
               }
               if (cl < Infinity && sv - cl > 0) {
                  // delta form with the kept residual S - s limited to +CAP_RESIDUAL_SIGMA * sigma
                  var res = S - sv;
                  S = cl + (res < lc.kres ? res : lc.kres);
                  if (S < 0)
                     S = 0;
               }
            }
            var val = Math.fround(sum / 9) * S;
            if (val > layer[gq])
               layer[gq] = val;
         }
      }
   }

   // ---------------------------------------------------------------- stars

   // Stars with finite x, y, mag, in input order, plus a coarse grid for
   // box queries. rCut is filled when a model is given.
   // Whether the removed layer S = original - starless shows light at (x, y): max of S over the
   // pixels whose centre lies within r of the position >= thr. A position outside the frame
   // cannot be judged: true.
   function removedLightAt(img, x, y, r, thr) {
      var w = img.width, h = img.height;
      if (!(x >= 0 && y >= 0 && x < w && y < h))
         return true;
      var j0 = Math.max(0, Math.floor(y - r - 0.5)), j1 = Math.min(h - 1, Math.ceil(y + r));
      var i0 = Math.max(0, Math.floor(x - r - 0.5)), i1 = Math.min(w - 1, Math.ceil(x + r));
      for (var j = j0; j <= j1; j++)
         for (var i = i0; i <= i1; i++) {
            var dx = i + 0.5 - x, dy = j + 0.5 - y;
            if (dx * dx + dy * dy > r * r)
               continue;
            var q = j * w + i;
            if (img.original[q] - img.starless[q] >= thr)
               return true;
         }
      return false;
   }

   // The listed stars as parallel arrays with a grid. img ({ original, starless, width, height,
   // sigma }, or null): with STAR_DETECT_SIGMA > 0 a star inside the frame without removed light
   // within STAR_MATCH_PX (removedLightAt) is not a star of this image and is left out
   // (notInImage). With a model: rCut per star, and extent[j] = 1 when the star needs a measured
   // extent (r_cut >= DIFFUSE_BRIGHT_RCUT_PX, or brighter than the brightest knot of a measured
   // model: its r_cut is extrapolated). minRcut > 0: stars with r_cut below it and no extent are
   // left out too (belowMin).
   function compileStars(stars, model, p, img, minRcut) {
      var sc = { n: 0, input: 0, invalid: 0, notInImage: 0, belowMin: 0, x: [], y: [], mag: [], src: [], rCut: [], extent: [], rMax: 0, match: p.STAR_MATCH_PX, grid: {} };
      if (!stars)
         return sc;
      if (typeof stars.length !== "number")
         throw new Error("StarshieldCore: stars must be an array");
      sc.input = stars.length;
      var thrD = img && p.STAR_DETECT_SIGMA > 0 ? p.STAR_DETECT_SIGMA * img.sigma : null;
      var magKnot = model && model.valid !== false && model.knots && model.knots.length > 0 ? +model.knots[0].mag : -Infinity;
      for (var k = 0; k < stars.length; k++) {
         var st = stars[k], x = +st.x, y = +st.y, mag = +st.mag;
         if (!isFinite(x) || !isFinite(y) || !isFinite(mag)) {
            sc.invalid++;
            continue;
         }
         if (thrD !== null && !removedLightAt(img, x, y, p.STAR_MATCH_PX, thrD)) {
            sc.notInImage++;
            continue;
         }
         var r = 0, ext = 0;
         if (model) {
            r = starCutRadius(model, mag);
            ext = (r >= p.DIFFUSE_BRIGHT_RCUT_PX || mag < magKnot) ? 1 : 0;
            if (minRcut > 0 && r < minRcut && ext === 0) {
               sc.belowMin++;
               continue;
            }
         }
         var j = sc.n++;
         sc.x.push(x);
         sc.y.push(y);
         sc.mag.push(mag);
         sc.src.push(k);
         if (model) {
            sc.rCut.push(r);
            sc.extent.push(ext);
            if (r > sc.rMax) sc.rMax = r;
         }
         var key = Math.floor(x / STAR_GRID_CELL) + ":" + Math.floor(y / STAR_GRID_CELL);
         if (!Object.prototype.hasOwnProperty.call(sc.grid, key))
            sc.grid[key] = [];
         sc.grid[key].push(j);
      }
      return sc;
   }

   // Indices of the compiled stars with xa <= x <= xb and ya <= y <= yb.
   function starsInBox(sc, xa, ya, xb, yb) {
      var out = [];
      if (sc.n === 0)
         return out;
      var ca = Math.floor(xa / STAR_GRID_CELL), cb = Math.floor(xb / STAR_GRID_CELL);
      var ra = Math.floor(ya / STAR_GRID_CELL), rb = Math.floor(yb / STAR_GRID_CELL);
      for (var cy = ra; cy <= rb; cy++)
         for (var cx = ca; cx <= cb; cx++) {
            var cell = sc.grid[cx + ":" + cy];
            if (!cell)
               continue;
            for (var k = 0; k < cell.length; k++) {
               var j = cell[k];
               if (sc.x[j] >= xa && sc.x[j] <= xb && sc.y[j] >= ya && sc.y[j] <= yb)
                  out.push(j);
            }
         }
      out.sort(function (a, b) { return a - b; });
      return out;
   }

   function medianOf(values) {
      var a = values.slice().sort(function (p, q) { return p - q; });
      return medianOfSorted(a, a.length);
   }

   // numpy-style quantile (linear interpolation) of a non-empty array
   function quantileOf(values, qt) {
      var a = values.slice().sort(function (p, q) { return p - q; });
      var pos = (a.length - 1) * qt, lo = Math.floor(pos), hi = Math.ceil(pos);
      return a[lo] + (a[hi] - a[lo]) * (pos - lo);
   }

   // Radius at which the ring statistic (the qt quantile over azimuth; 0.5 = the
   // median) of S = original - starless around (x, y) falls below thr. Rings:
   // pixels whose centre lies at d in [k, k + 1), k = 0 .. kMax; ring radius =
   // mean d of its pixels; linear interpolation between the last ring at or
   // above thr and the first one below.
   // Returns -1 when ring 0 is already below thr, kMax + 1 when no ring is.
   function ringCrossing(original, starless, width, x, y, kMax, thr, rings, qt) {
      var k, i, j;
      for (k = 0; k <= kMax; k++) {
         rings.v[k].length = 0;
         rings.d[k] = 0;
      }
      var i0 = Math.floor(x - kMax - 1), i1 = Math.ceil(x + kMax + 1);
      var j0 = Math.floor(y - kMax - 1), j1 = Math.ceil(y + kMax + 1);
      for (j = j0; j <= j1; j++) {
         var dy = j + 0.5 - y, base = j * width;
         for (i = i0; i <= i1; i++) {
            var dx = i + 0.5 - x, d = Math.sqrt(dx * dx + dy * dy);
            k = Math.floor(d);
            if (k > kMax)
               continue;
            rings.v[k].push(original[base + i] - starless[base + i]);
            rings.d[k] += d;
         }
      }
      var prevM = 0, prevR = 0;
      for (k = 0; k <= kMax; k++) {
         var n = rings.v[k].length;
         if (n === 0)
            continue;
         var m = qt === 0.5 ? medianOf(rings.v[k]) : quantileOf(rings.v[k], qt), rk = rings.d[k] / n;
         if (m < thr) {
            if (k === 0)
               return -1;
            return prevR + (prevM - thr) / (prevM - m) * (rk - prevR);
         }
         prevM = m;
         prevR = rk;
      }
      return kMax + 1;
   }

   function objectWindowHalf(o, scaleArcsec, p) {
      var rsem = 0.5 * (+o.maj) * 60 / scaleArcsec;
      return Math.floor(clampTo(p.WINDOW_FACTOR * rsem + p.WINDOW_PAD_PX, p.WINDOW_MIN_PX, p.WINDOW_MAX_PX));
   }

   function starRadiusModel(original, starless, width, height, stars, sigma, options) {
      options = options || {};
      for (var ok in options)
         if (Object.prototype.hasOwnProperty.call(options, ok) && ok !== "objects" && ok !== "scaleArcsec" && ok !== "overrides")
            throw new Error("starRadiusModel: unknown option '" + ok + "'");
      var p = restoreParams(options.overrides);
      checkFrame("starRadiusModel", width, height);
      checkPixels("starRadiusModel", "original", original, width * height);
      checkPixels("starRadiusModel", "starless", starless, width * height);
      if (!(sigma > 0) || !isFinite(sigma))
         throw new Error("starRadiusModel: bad sigma " + sigma);
      var objects = options.objects || null;
      if (objects !== null && !(options.scaleArcsec > 0 && isFinite(options.scaleArcsec)))
         throw new Error("starRadiusModel: objects need options.scaleArcsec");

      var sc = compileStars(stars, null, p, { original: original, starless: starless, width: width, height: height, sigma: sigma }, 0);
      var rMaxP = p.STAR_R_MAX_PX, kMax = Math.ceil(rMaxP), thr = p.STAR_RING_SIGMA * sigma;
      var stats = { input: sc.input, invalid: sc.invalid, notInImage: sc.notInImage, edge: 0, crowded: 0, nearObject: 0, measured: 0, undetected: 0, unresolved: 0 };
      var wins = [];
      if (objects !== null)
         for (var q = 0; q < objects.length; q++) {
            var o = objects[q];
            if (isFinite(+o.x) && isFinite(+o.y) && isFinite(+o.maj) && +o.maj >= 0)
               wins.push({ x: Math.floor(+o.x), y: Math.floor(+o.y), R: objectWindowHalf(o, options.scaleArcsec, p) });
         }
      var rings = { v: [], d: new Float64Array(kMax + 1) };
      for (var k = 0; k <= kMax; k++)
         rings.v.push([]);
      var meas = [];
      for (var j = 0; j < sc.n; j++) {
         var x = sc.x[j], y = sc.y[j];
         if (x - kMax - 1 < 0 || y - kMax - 1 < 0 || x + kMax + 2 > width || y + kMax + 2 > height) {
            stats.edge++;
            continue;
         }
         var inObj = false, t;
         for (t = 0; t < wins.length; t++)
            if (Math.abs(Math.floor(x) - wins[t].x) <= wins[t].R && Math.abs(Math.floor(y) - wins[t].y) <= wins[t].R) {
               inObj = true;
               break;
            }
         if (inObj) {
            stats.nearObject++;
            continue;
         }
         // isolation scaled to the star: its rings are used out to the nearest other listed star of
         // this image (lim = floor of that distance; kMax when none is closer than STAR_R_MAX_PX);
         // a star whose crossing lies beyond lim (or lim < 2) is crowded
         var near = starsInBox(sc, x - rMaxP, y - rMaxP, x + rMaxP, y + rMaxP), dn2 = Infinity;
         for (t = 0; t < near.length; t++) {
            var e = near[t];
            if (e !== j) {
               var d2n = (sc.x[e] - x) * (sc.x[e] - x) + (sc.y[e] - y) * (sc.y[e] - y);
               if (d2n < dn2)
                  dn2 = d2n;
            }
         }
         var lim = dn2 < rMaxP * rMaxP ? Math.floor(Math.sqrt(dn2)) : kMax;
         if (lim < 2) {
            stats.crowded++;
            continue;
         }
         var r = ringCrossing(original, starless, width, x, y, lim, thr, rings, 0.5);
         if (r < 0) {
            stats.undetected++;
            continue;
         }
         if (r > lim && lim < kMax) {
            stats.crowded++;
            continue;
         }
         if (r > rMaxP) {
            stats.unresolved++;
            r = rMaxP;
         }
         stats.measured++;
         meas.push({ mag: sc.mag[j], r: r });
      }

      // bins of STAR_BIN_MAG, robust statistic, monotone from the faint end
      var bins = {}, keys = [];
      for (t = 0; t < meas.length; t++) {
         var b = Math.floor(meas[t].mag / p.STAR_BIN_MAG);
         if (!Object.prototype.hasOwnProperty.call(bins, b)) {
            bins[b] = [];
            keys.push(b);
         }
         bins[b].push(meas[t]);
      }
      keys.sort(function (a1, a2) { return a1 - a2; });
      var table = [], running = -Infinity;
      for (t = keys.length - 1; t >= 0; t--) {
         var list = bins[keys[t]], rs = [], ms = [];
         for (var u = 0; u < list.length; u++) {
            rs.push(list[u].r);
            ms.push(list[u].mag);
         }
         var row = {
            magLo: keys[t] * p.STAR_BIN_MAG, magHi: (keys[t] + 1) * p.STAR_BIN_MAG, magKnot: medianOf(ms),
            n: list.length, rMedian: medianOf(rs), rQuantile: quantileOf(rs, p.STAR_BIN_QUANTILE),
            used: list.length >= p.STAR_BIN_MIN_STARS, rUsed: null
         };
         if (row.used) {
            running = Math.max(running, row.rQuantile);
            row.rUsed = clampTo(running, p.STAR_R_MIN_PX, p.STAR_R_MAX_PX);
         }
         table.unshift(row);
      }
      var knots = [];
      for (t = 0; t < table.length; t++)
         if (table[t].used)
            knots.push({ mag: table[t].magKnot, r: table[t].rUsed });
      // fallback when no bin is usable (valid false, fallback true, one flat knot), never the cap:
      // (1) the STAR_BIN_QUANTILE quantile of all measured radii; (2) none measured: per-star
      // crossings of the lower quartile over azimuth (tolerates neighbours, no isolation) of
      // the stars not at the edge and not near an object; (3) none of those either: STAR_R_MIN_PX
      var valid = knots.length > 0, reason = null, all = [], allM = [];
      if (!valid && meas.length > 0) {
         for (t = 0; t < meas.length; t++) {
            all.push(meas[t].r);
            allM.push(meas[t].mag);
         }
         reason = "no magnitude bin with " + p.STAR_BIN_MIN_STARS + " measured stars: one radius from all " + meas.length + " measured stars";
      } else if (!valid) {
         for (j = 0; j < sc.n; j++) {
            var xf = sc.x[j], yf = sc.y[j], inW = false;
            if (xf - kMax - 1 < 0 || yf - kMax - 1 < 0 || xf + kMax + 2 > width || yf + kMax + 2 > height)
               continue;
            for (t = 0; t < wins.length && !inW; t++)
               inW = Math.abs(Math.floor(xf) - wins[t].x) <= wins[t].R && Math.abs(Math.floor(yf) - wins[t].y) <= wins[t].R;
            if (inW)
               continue;
            var rf = ringCrossing(original, starless, width, xf, yf, kMax, thr, rings, 0.25);
            if (rf < 0)
               continue;
            all.push(Math.min(rf, rMaxP));
            allM.push(sc.mag[j]);
         }
         reason = all.length > 0 ? "no star measurable in isolation: one radius from the lower-quartile profiles of " + all.length + " stars"
            : "no listed star measurable on this frame: r_cut = STAR_R_MIN_PX";
      }
      if (!valid) {
         var fm = allM.length ? medianOf(allM) : (sc.n ? medianOf(sc.mag) : 0);
         knots.push({ mag: fm, r: all.length ? clampTo(quantileOf(all, p.STAR_BIN_QUANTILE), p.STAR_R_MIN_PX, p.STAR_R_MAX_PX) : p.STAR_R_MIN_PX });
      }
      stats.fallbackStars = reason !== null && meas.length === 0 ? all.length : 0;
      return {
         knots: knots, table: table, valid: valid, fallback: !valid, fallbackReason: reason, rMin: p.STAR_R_MIN_PX, rMax: p.STAR_R_MAX_PX,
         thresholdSigma: p.STAR_RING_SIGMA, binMag: p.STAR_BIN_MAG, quantile: p.STAR_BIN_QUANTILE,
         minStars: p.STAR_BIN_MIN_STARS, stats: stats
      };
   }

   // r_cut(mag): linear between knots (sorted by mag); brighter than the first
   // knot: linear extrapolation with the slope of the two brightest knots
   // (flat with one knot); fainter than the last knot: flat. Clamped to
   // [rMin, rMax]; rMax when the model has no knots.
   function starCutRadius(model, mag) {
      if (!model || !model.knots)
         throw new Error("starCutRadius: model without knots");
      var kn = model.knots, n = kn.length, lo = +model.rMin, hi = +model.rMax, r;
      if (!(lo >= 0) || !(hi >= lo))
         throw new Error("starCutRadius: bad rMin/rMax " + model.rMin + "/" + model.rMax);
      if (n === 0)
         return hi;
      if (!(mag > kn[0].mag)) {
         r = kn[0].r;
         if (n >= 2 && kn[1].mag > kn[0].mag && isFinite(mag))
            r = kn[0].r + (kn[1].r - kn[0].r) * (mag - kn[0].mag) / (kn[1].mag - kn[0].mag);
      } else if (!(mag < kn[n - 1].mag))
         r = kn[n - 1].r;
      else {
         var k = 1;
         while (kn[k].mag <= mag)
            k++;
         var a = kn[k - 1], b = kn[k];
         r = b.mag === a.mag ? Math.max(a.r, b.r) : a.r + (b.r - a.r) * (mag - a.mag) / (b.mag - a.mag);
      }
      return clampTo(r, lo, hi);
   }

   // ---------------------------------------------------------------- restore run

   function checkRestoreInputs(fn, original, starless, width, height, objects, scaleArcsec, sigma) {
      checkFrame(fn, width, height);
      var nPix = width * height;
      checkPixels(fn, "original", original, nPix);
      checkPixels(fn, "starless", starless, nPix);
      if (!(scaleArcsec > 0) || !isFinite(scaleArcsec))
         throw new Error(fn + ": bad pixel scale " + scaleArcsec);
      if (!(sigma > 0) || !isFinite(sigma))
         throw new Error(fn + ": bad sigma " + sigma);
      if (!objects || typeof objects.length !== "number")
         throw new Error(fn + ": objects must be an array");
   }

   function restoreWeights(original, starless, width, height, objects, scaleArcsec, sigma, overrides) {
      var p = restoreParams(overrides);
      checkRestoreInputs("restoreWeights", original, starless, width, height, objects, scaleArcsec, sigma);
      return runRestore(original, starless, width, height, objects, scaleArcsec, sigma, p, null);
   }

   function restoreLayer(original, starless, width, height, objects, scaleArcsec, sigma, options) {
      options = options || {};
      for (var ok in options)
         if (Object.prototype.hasOwnProperty.call(options, ok) && ok !== "overrides" && ok !== "stars" && ok !== "starModel" && ok !== "returnWeights" && ok !== "inspect")
            throw new Error("restoreLayer: unknown option '" + ok + "'");
      var p = restoreParams(options.overrides);
      checkRestoreInputs("restoreLayer", original, starless, width, height, objects, scaleArcsec, sigma);
      var hasStars = options.stars && options.stars.length > 0;
      if (hasStars && !options.starModel)
         throw new Error("restoreLayer: stars need options.starModel (starRadiusModel)");
      var sc = compileStars(hasStars ? options.stars : null, hasStars ? options.starModel : null, p,
         { original: original, starless: starless, width: width, height: height, sigma: sigma }, 0);
      var insp = null;
      if (options.inspect === true)
         insp = function () { return true; };
      else if (options.inspect && typeof options.inspect.length === "number") {
         var want = {};
         for (var t = 0; t < options.inspect.length; t++)
            want[options.inspect[t]] = true;
         insp = function (k) { return want[k] === true; };
      } else if (options.inspect !== undefined && options.inspect !== false && options.inspect !== null)
         throw new Error("restoreLayer: inspect must be true or an array of object indices");
      return runRestore(original, starless, width, height, objects, scaleArcsec, sigma, p, sc, options.returnWeights !== false, insp);
   }

   // index of the compiled star nearest to (px, py) within r, or -1
   function nearestStar(sc, px, py, r) {
      var near = starsInBox(sc, px - r, py - r, px + r, py + r), best = -1, bd = Infinity;
      for (var t = 0; t < near.length; t++) {
         var dx = sc.x[near[t]] - px, dy = sc.y[near[t]] - py, d = dx * dx + dy * dy;
         if (d <= r * r && d < bd) {
            bd = d;
            best = near[t];
         }
      }
      return best;
   }

   // Evidence of a galaxy beyond the stars: max of s over the region pixels whose
   // centre lies farther than factor * r_cut from every listed star (-Infinity
   // when there is none). z.km marks the window pixels near a star.
   function keepEvidence(sc, x0, y0, ww, wh, rb, seedRoot, factor, mark, z) {
      var label = z.label, s = z.s, km = z.km, t, ii, jj;
      var reach = factor * sc.rMax;
      var near = starsInBox(sc, x0 - reach, y0 - reach, x0 + ww + reach, y0 + wh + reach);
      for (t = 0; t < near.length; t++) {
         var j = near[t], rk = factor * sc.rCut[j], sx = sc.x[j], sy = sc.y[j];
         var ja = Math.max(0, Math.floor(sy - rk - 0.5) - y0), jb = Math.min(wh - 1, Math.ceil(sy + rk) - y0);
         var ia = Math.max(0, Math.floor(sx - rk - 0.5) - x0), ib = Math.min(ww - 1, Math.ceil(sx + rk) - x0);
         for (jj = ja; jj <= jb; jj++)
            for (ii = ia; ii <= ib; ii++) {
               var dx = x0 + ii + 0.5 - sx, dy = y0 + jj + 0.5 - sy;
               if (dx * dx + dy * dy <= rk * rk)
                  km[jj * ww + ii] = mark;
            }
      }
      var best = -Infinity;
      for (jj = rb.y0; jj <= rb.y1; jj++)
         for (ii = rb.x0; ii <= rb.x1; ii++) {
            var q = jj * ww + ii;
            if (label[q] === seedRoot && km[q] !== mark && s[q] > best)
               best = s[q];
         }
      return best;
   }

   // any compiled star within r of (px, py)
   function starNear(sc, px, py, r) {
      var near = starsInBox(sc, px - r, py - r, px + r, py + r);
      for (var t = 0; t < near.length; t++) {
         var dx = sc.x[near[t]] - px, dy = sc.y[near[t]] - py;
         if (dx * dx + dy * dy <= r * r)
            return true;
      }
      return false;
   }


   // layer mode when sc !== null (compiled stars, possibly none)
   function runRestore(original, starless, width, height, objects, scaleArcsec, sigma, p, sc, wantWeights, insp) {
      var nPix = width * height;
      var seedMin = p.SEED_MIN_SIGMA * sigma;
      var thr = p.THRESHOLD_SIGMA * sigma;
      var hmin = p.HMIN_SIGMA * sigma;
      var margin = p.NEIGHBOUR_MARGIN_SIGMA * sigma;
      var side = 2 * Math.floor(p.WINDOW_MAX_PX) + 1;
      var capW = Math.min(side, width), capH = Math.min(side, height);
      var B = p.FOOTPRINT_BOX_R;
      var growing = p.GROW_MIN_PX >= 1 || p.GROW_FACTOR > 0;
      var z = makeRestoreScratch(capW * capH, (capW + 4) * (capH + 4), growing ? (capW + 2 * B) * (capH + 2 * B) : 0);
      var layerMode = sc !== null;
      if (layerMode) {
         z.gd = new Int32Array(capW * capH);     // guarded: object number + 1
         z.capS = new Float64Array(capW * capH); // cap level (smoothed units)
         z.capM = new Int32Array(capW * capH);   // cap valid: object number + 1
         z.sm = new Int32Array(capW * capH);     // inside a listed star's disc
         z.skS = new Float64Array(capW * capH);  // skipped annulus level (star-only test)
         z.skM = new Int32Array(capW * capH);    // skS valid: object number + 1
         z.km = new Int32Array(capW * capH);     // within STAR_KEEP_FACTOR * r_cut of a listed star
      }
      // restoreWeights: the Float32 map directly. restoreLayer: the 3x3 sums
      // (weight = sum / 9, exactly the Float32 values) in a Uint8 map.
      var weights = layerMode ? null : new Float32Array(nPix);
      var wk = layerMode ? new Uint8Array(nPix) : null;
      var un = new Uint8Array(nPix);   // bit 1: region before growth, bit 2: after growth (painted)
      var rows = [];
      var stats = {
         input: objects.length, processed: 0, restored: 0, nothingRemoved: 0,
         skippedOffFrame: 0, skippedInvalid: 0, regionAreaSum: 0, regionAreaUnion: 0,
         fraction: 0, fractionSum: 0, weightNonZero: 0, weightAtLeastHalf: 0,
         sigma: sigma, seedMin: seedMin, threshold: thr, hmin: hmin,
         width: width, height: height,
         grownAreaSum: 0, grownAreaUnion: 0, fractionGrown: 0, growCapped: 0,
         windowGrownObjects: 0, windowEdgeAtMax: 0
      };
      var layer = null, lc = null, starHit = null;
      if (layerMode) {
         layer = new Float64Array(nPix);
         lc = { layer: layer, wk: wk, original: original, starless: starless, height: height, caps: [], capped: false, mark: 0, kres: p.CAP_RESIDUAL_SIGMA * sigma, seedMin: seedMin };
         stats.annulusSkipped = 0;
         stats.seedStarsKept = 0;
         stats.guardedObjects = 0;
         stats.guardedPx = 0;
         starHit = new Uint8Array(sc.n);
         stats.starOnly = 0;
         stats.starsInput = sc.input;
         stats.starsInvalid = sc.invalid;
         stats.starsNotInImage = sc.notInImage;
         stats.starsCut = 0;
         stats.starCaps = 0;
      }

      objLoop: for (var k = 0; k < objects.length; k++) {
         var o = objects[k], row = {}, key;
         for (key in o)
            if (Object.prototype.hasOwnProperty.call(o, key))
               row[key] = o[key];
         row.status = null;
         row.rsemPx = null;
         row.windowR = null;
         row.seedRadiusPx = null;
         row.seedX = null;
         row.seedY = null;
         row.seedPeakSigma = null;
         row.areaPx = 0;
         row.radiusEqPx = 0;
         row.touchesEdge = false;
         row.otherLabels = null;
         row.neighbours = null;
         row.neighboursTotal = null;
         row.grownAreaPx = 0;
         row.grownRadiusEqPx = 0;
         row.growCap = null;
         row.growSteps = 0;
         row.growCapped = false;
         row.windowGrown = 0;
         row.touchesWindowEdge = false;
         if (sc !== null) {
            row.seedIsStar = null;
            row.seedStarKept = null;
            row.evidenceSigma = null;
            row.starsCut = 0;
            row.stars = [];
            row.guardedPx = 0;
         }
         rows.push(row);

         var x = +o.x, y = +o.y, maj = +o.maj;
         if (!isFinite(x) || !isFinite(y) || !isFinite(maj) || maj < 0) {
            row.status = "invalid";
            stats.skippedInvalid++;
            continue;
         }
         var cx = Math.floor(x), cy = Math.floor(y);
         if (cx < 0 || cy < 0 || cx >= width || cy >= height) {
            row.status = "off-frame";
            stats.skippedOffFrame++;
            continue;
         }
         stats.processed++;

         var rsem = 0.5 * maj * 60 / scaleArcsec;
         var R = Math.floor(clampTo(p.WINDOW_FACTOR * rsem + p.WINDOW_PAD_PX, p.WINDOW_MIN_PX, p.WINDOW_MAX_PX));
         var rs = clampTo(p.SEED_RADIUS_FACTOR * rsem, p.SEED_RADIUS_MIN_PX, p.SEED_RADIUS_MAX_PX);
         row.rsemPx = rsem;
         row.windowR = R;
         row.seedRadiusPx = rs;
         // ---- window attempts: while the final region touches a window edge that is
         // not a frame edge, redo the object with R doubled (up to WINDOW_MAX_PX)
         var nGrown = 0, innerTouch = false;
         attempt: for (;;) {
         var amark = ++z.attempt;
         row.windowR = R;
         var x0 = Math.max(0, cx - R), x1 = Math.min(width - 1, cx + R);
         var y0 = Math.max(0, cy - R), y1 = Math.min(height - 1, cy + R);
         var ww = x1 - x0 + 1, wh = y1 - y0 + 1;
         smoothWindow(original, starless, width, x0, y0, ww, wh, z);
         var s = z.s;

         // seed: the brightest pixel of s within rs of (x, y) (ties: first in row
         // order; no pixel in the disc: the pixel (floor(x), floor(y))). With
         // listed stars, pixels of star labels only count when no other pixel
         // reaches SEED_MIN.
         var rs2 = rs * rs, allQ = -1, allV = -Infinity, j, i, dx, dy, sq;
         var ja = Math.max(y0, Math.floor(y - 0.5 - rs)), jb = Math.min(y1, Math.ceil(y - 0.5 + rs));
         var ia = Math.max(x0, Math.floor(x - 0.5 - rs)), ib = Math.min(x1, Math.ceil(x - 0.5 + rs));
         var disc = [];
         for (j = ja; j <= jb; j++) {
            dy = j + 0.5 - y;
            for (i = ia; i <= ib; i++) {
               dx = i + 0.5 - x;
               if (dx * dx + dy * dy > rs2)
                  continue;
               sq = (j - y0) * ww + (i - x0);
               disc.push(sq);
               if (s[sq] > allV) {
                  allV = s[sq];
                  allQ = sq;
               }
            }
         }
         if (allQ < 0) {
            allQ = (cy - y0) * ww + (cx - x0);
            allV = s[allQ];
            disc.push(allQ);
         }
         row.seedX = x0 + allQ % ww;
         row.seedY = y0 + Math.floor(allQ / ww);
         row.seedPeakSigma = allV / sigma;
         if (!(allV >= seedMin)) {
            row.status = "nothing removed";
            stats.nothingRemoved++;
            continue objLoop;
         }

         // segmentation of the whole window; label[] then holds roots
         var nl = segmentWindow(ww, wh, thr, hmin, z);
         var label = z.label, parent = z.parent, peak = z.peak, peakAt = z.peakAt;
         var count = z.count, lb, jj, ii, rq;
         for (lb = 1; lb <= nl; lb++)
            count[lb] = 0;
         for (rq = 0, jj = ww * wh; rq < jj; rq++)
            if (label[rq] !== 0) {
               label[rq] = findRoot(parent, label[rq]);
               count[label[rq]]++;
            }

         var seedQ = allQ, isStarSeed = false;
         if (layerMode && sc.n > 0) {
            // star label: a label whose peak pixel centre lies within STAR_MATCH_PX of a listed star
            var nQ = -1, nV = -Infinity, sQ = -1, sV = -Infinity, smk = amark;
            for (var dq = 0; dq < disc.length; dq++) {
               sq = disc[dq];
               var lq = label[sq], star = false;
               if (lq !== 0) {
                  if (z.slStamp[lq] !== smk) {
                     z.slStamp[lq] = smk;
                     z.slFlag[lq] = starNear(sc, x0 + peakAt[lq] % ww + 0.5, y0 + Math.floor(peakAt[lq] / ww) + 0.5, sc.match) ? 1 : 0;
                  }
                  star = z.slFlag[lq] === 1;
               }
               if (star) {
                  if (s[sq] > sV) {
                     sV = s[sq];
                     sQ = sq;
                  }
               } else if (s[sq] > nV) {
                  nV = s[sq];
                  nQ = sq;
               }
            }
            if (nV >= seedMin)
               seedQ = nQ;
            else if (sV >= seedMin) {
               seedQ = sQ;
               isStarSeed = true;
            } else
               seedQ = -1;
            if (seedQ >= 0) {
               row.seedX = x0 + seedQ % ww;
               row.seedY = y0 + Math.floor(seedQ / ww);
               row.seedPeakSigma = s[seedQ] / sigma;
            }
         }
         if (layerMode)
            row.seedIsStar = seedQ >= 0 ? isStarSeed : null;
         if (seedQ < 0 || label[seedQ] === 0) {
            // label[seedQ] === 0 only when SEED_MIN_SIGMA <= THRESHOLD_SIGMA and the seed sits at T
            row.status = "nothing removed";
            stats.nothingRemoved++;
            continue objLoop;
         }
         var seedRoot = label[seedQ];

         var area = 0;
         var rb = { x0: ww, x1: -1, y0: wh, y1: -1 };
         for (jj = 0; jj < wh; jj++) {
            rq = jj * ww;
            for (ii = 0; ii < ww; ii++) {
               if (label[rq + ii] !== seedRoot)
                  continue;
               z.pre[area] = rq + ii;
               area++;
               if (ii < rb.x0) rb.x0 = ii;
               if (ii > rb.x1) rb.x1 = ii;
               if (jj < rb.y0) rb.y0 = jj;
               if (jj > rb.y1) rb.y1 = jj;
            }
         }
         var touches = rb.x0 === 0 || rb.y0 === 0 || rb.x1 === ww - 1 || rb.y1 === wh - 1;
         var nRoots = 0;
         for (lb = 1; lb <= nl; lb++)
            if (parent[lb] === lb)
               nRoots++;
         var touching = touchingLabels(ww, wh, rb, seedRoot, amark, z);

         row.areaPx = area;
         row.radiusEqPx = Math.sqrt(area / Math.PI);
         row.touchesEdge = touches;
         row.otherLabels = nRoots - 1;
         row.neighboursTotal = touching.length;
         row.neighbours = [];
         for (var t = 0; t < touching.length && t < NEIGHBOURS_MAX; t++) {
            var lt = touching[t], pa = z.peakAt[lt];
            row.neighbours.push({
               x: x0 + pa % ww, y: y0 + Math.floor(pa / ww),
               peakSigma: z.peak[lt] / sigma, areaPx: count[lt], saddleSigma: z.saddle[lt] / sigma
            });
         }

         // skirt growth: all labels of the window grow into StarNet's footprint
         var grb = rb, gArea = area;
         var gCap = Math.floor(Math.max(p.GROW_MIN_PX, p.GROW_FACTOR * row.radiusEqPx));
         row.growCap = gCap;
         if (gCap > 0) {
            footprintWindow(original, starless, width, height, x0, y0, ww, wh, p.FOOTPRINT_BOX_R, p.FOOTPRINT_SIGMA * sigma, z);
            var gr = growLabels(ww, wh, gCap, seedRoot, p.GROW_OTHER_FACTOR, nl, z);
            row.growSteps = gr.steps;
            row.growCapped = gr.capped;
            grb = { x0: ww, x1: -1, y0: wh, y1: -1 };
            gArea = 0;
            for (jj = 0; jj < wh; jj++) {
               rq = jj * ww;
               for (ii = 0; ii < ww; ii++)
                  if (label[rq + ii] === seedRoot) {
                     gArea++;
                     if (ii < grb.x0) grb.x0 = ii;
                     if (ii > grb.x1) grb.x1 = ii;
                     if (jj < grb.y0) grb.y0 = jj;
                     if (jj > grb.y1) grb.y1 = jj;
                  }
            }
         }
         row.grownAreaPx = gArea;
         row.grownRadiusEqPx = Math.sqrt(gArea / Math.PI);
         innerTouch = (grb.x0 === 0 && x0 > 0) || (grb.x1 === ww - 1 && x1 < width - 1) ||
            (grb.y0 === 0 && y0 > 0) || (grb.y1 === wh - 1 && y1 < height - 1);
         if (innerTouch && p.WINDOW_REGROW === 1 && R < Math.floor(p.WINDOW_MAX_PX)) {
            R = Math.min(2 * R, Math.floor(p.WINDOW_MAX_PX));
            nGrown++;
            continue attempt;
         }
         break;
         }
         // ---- end of the window attempts
         row.windowR = R;
         row.windowGrown = nGrown;
         row.touchesWindowEdge = innerTouch;

         if (insp && insp(k)) {
            // diagnostics: window ownership after growth (1 = the object, 2 = another label) and footprint
            var own = new Uint8Array(ww * wh);
            for (rq = 0; rq < ww * wh; rq++)
               own[rq] = label[rq] === 0 ? 0 : (label[rq] === seedRoot ? 1 : 2);
            row.inspect = { x0: x0, y0: y0, width: ww, height: wh, owner: own, footprint: gCap > 0 ? z.F.slice(0, ww * wh) : null };
         }

         // caps (layer path): neighbour guard, then star discs, both in the cap map
         var mark = k + 1, nGuard = 0, caps = [];
         if (layerMode) {
            if (p.NEIGHBOUR_GUARD_PX > 0) {
               nGuard = guardRegion(ww, wh, grb, seedRoot, seedQ, p.NEIGHBOUR_GUARD_PX, margin, mark, z);
               row.guardedPx = nGuard;
            }
            if (sc.n > 0) {
               var allCaps = regionCaps(sc, x0, y0, ww, grb, seedRoot, z, p.STAR_ANNULUS_PX);
               var keepJ = -1, evidence = -Infinity;
               if (isStarSeed) {
                  // seed on a star label: all or nothing. The seed star is the listed star
                  // nearest to the label's peak; E = max s over the region pixels farther than
                  // STAR_KEEP_FACTOR * r_cut from every listed star.
                  var pk = peakAt[seedRoot];
                  keepJ = nearestStar(sc, x0 + pk % ww + 0.5, y0 + Math.floor(pk / ww) + 0.5, sc.match);
                  evidence = keepEvidence(sc, x0, y0, ww, wh, grb, seedRoot, p.STAR_KEEP_FACTOR, mark, z);
                  row.evidenceSigma = evidence > -Infinity ? evidence / sigma : null;
                  row.seedStarKept = evidence >= seedMin;
               }
               caps = [];
               for (t = 0; t < allCaps.length; t++)
                  if (allCaps[t].j !== keepJ)
                     caps.push(allCaps[t]);
               if (keepJ >= 0 && !(evidence >= seedMin)) {
                  // no galaxy beyond the star: "star only", nothing given back
                  row.starsCut = allCaps.length;
                  for (t = 0; t < allCaps.length && t < STARS_PER_ROW_MAX; t++) {
                     var so = starEntry(sc, allCaps[t].j, allCaps[t].L, sigma);
                     so.kept = false;
                     so.annulusSkipped = false;
                     row.stars.push(so);
                  }
                  row.status = "star only";
                  stats.starOnly++;
                  continue;
               }
               if (caps.length > 0)
                  starDiscCaps(sc, caps, x0, y0, ww, wh, grb, seedRoot, seedQ, margin, seedMin, mark, z);
               row.starsCut = caps.length;
               if (keepJ >= 0) {
                  // the kept seed star: no cap of any kind
                  stats.seedStarsKept++;
                  var ke = null;
                  for (t = 0; t < allCaps.length; t++)
                     if (allCaps[t].j === keepJ)
                        ke = starEntry(sc, keepJ, allCaps[t].L, sigma);
                  if (ke === null)
                     ke = starEntry(sc, keepJ, null, sigma);
                  ke.kept = true;
                  ke.annulusSkipped = false;
                  row.stars.push(ke);
               }
               for (t = 0; t < caps.length; t++) {
                  starHit[caps[t].j] = 1;
                  if (caps[t].skipped)
                     stats.annulusSkipped++;
                  if (row.stars.length < STARS_PER_ROW_MAX) {
                     var se = starEntry(sc, caps[t].j, caps[t].L, sigma);
                     se.kept = false;
                     se.annulusSkipped = caps[t].skipped;
                     row.stars.push(se);
                  }
               }
               stats.starCaps += caps.length;
               if (keepJ < 0 && caps.length > 0) {
                  if (cappedRegionMax(ww, grb, seedRoot, mark, z) < seedMin) {
                     row.status = "star only";
                     stats.starOnly++;
                     continue;
                  }
               }
            }
            lc.caps = caps;
            lc.capped = nGuard > 0 || caps.length > 0;
            lc.mark = mark;
         }
         paintRegion(weights, un, width, height, x0, y0, ww, wh, grb, seedRoot, z, lc, p.DILATE_OTHER_LABELS === 1);
         for (t = 0; t < area; t++) {
            var pq = z.pre[t];
            un[(y0 + Math.floor(pq / ww)) * width + x0 + pq % ww] |= 1;
         }
         row.status = "restored";
         stats.restored++;
         if (row.windowGrown > 0)
            stats.windowGrownObjects++;
         if (row.touchesWindowEdge)
            stats.windowEdgeAtMax++;
         stats.regionAreaSum += area;
         stats.grownAreaSum += gArea;
         if (row.growCapped)
            stats.growCapped++;
         if (nGuard > 0) {
            stats.guardedObjects++;
            stats.guardedPx += nGuard;
         }
      }

      var nz = 0, half = 0, nu = 0, ng = 0, g;
      if (layerMode) {
         // S < 0 (and NaN) keep the uncapped rule: layer = S * W, as composeRestored
         for (g = 0; g < nPix; g++) {
            var kq = wk[g];
            if (kq !== 0) {
               nz++;
               if (kq >= 5)
                  half++;
               var Sq = original[g] - starless[g];
               if (!(Sq >= 0))
                  layer[g] = Sq * Math.fround(kq / 9);
            }
         }
         for (var h = 0; h < starHit.length; h++)
            stats.starsCut += starHit[h];
         if (wantWeights) {
            weights = new Float32Array(nPix);
            for (g = 0; g < nPix; g++)
               if (wk[g] !== 0)
                  weights[g] = wk[g] / 9;
         }
      } else {
         for (g = 0; g < nPix; g++) {
            var wv = weights[g];
            if (wv > 0) {
               nz++;
               if (wv >= 0.5)
                  half++;
            }
         }
      }
      for (g = 0; g < nPix; g++) {
         nu += un[g] & 1;
         ng += un[g] >> 1;
      }
      stats.weightNonZero = nz;
      stats.weightAtLeastHalf = half;
      stats.regionAreaUnion = nu;
      stats.fraction = nu / nPix;
      stats.fractionSum = stats.regionAreaSum / nPix;
      stats.grownAreaUnion = ng;
      stats.fractionGrown = ng / nPix;
      if (layerMode)
         return { layer: layer, weights: weights, rows: rows, stats: stats };
      return { weights: weights, rows: rows, stats: stats };
   }

   function starEntry(sc, j, L, sigma) {
      return { x: sc.x[j], y: sc.y[j], mag: sc.mag[j], rCut: sc.rCut[j], capSigma: L === null ? null : L / sigma, index: sc.src[j] };
   }

   // Listed stars whose disc (d < rCut) holds a region pixel centre; cap level L
   // = median of s over the region pixels with rCut <= d <= rCut + annulus, 0
   // when there are none. Brightest first (ties: input order).
   function regionCaps(sc, x0, y0, ww, rb, seedRoot, z, annulus) {
      var label = z.label, s = z.s, caps = [];
      var cand = starsInBox(sc, x0 + rb.x0 - sc.rMax, y0 + rb.y0 - sc.rMax, x0 + rb.x1 + 1 + sc.rMax, y0 + rb.y1 + 1 + sc.rMax);
      for (var t = 0; t < cand.length; t++) {
         var j = cand[t], sx = sc.x[j], sy = sc.y[j], rc = sc.rCut[j], ra = rc + annulus;
         var j0 = Math.max(rb.y0, Math.floor(sy - ra - 0.5) - y0), j1 = Math.min(rb.y1, Math.ceil(sy + ra) - y0);
         var i0 = Math.max(rb.x0, Math.floor(sx - ra - 0.5) - x0), i1 = Math.min(rb.x1, Math.ceil(sx + ra) - x0);
         var hit = false, ann = [];
         for (var jj = j0; jj <= j1; jj++) {
            var dy = y0 + jj + 0.5 - sy;
            for (var ii = i0; ii <= i1; ii++) {
               var q = jj * ww + ii;
               if (label[q] !== seedRoot)
                  continue;
               var dx = x0 + ii + 0.5 - sx, d2 = dx * dx + dy * dy;
               if (d2 < rc * rc)
                  hit = true;
               else if (d2 <= ra * ra)
                  ann.push(s[q]);
            }
         }
         if (hit)
            caps.push({ j: j, x: sx, y: sy, r2: rc * rc, L: ann.length > 0 ? medianOf(ann) : 0 });
      }
      caps.sort(function (a, b) { return sc.mag[a.j] - sc.mag[b.j] || a.j - b.j; });
      return caps;
   }

   // max over the region of s, capped by the cap map and by the skipped
   // annulus levels (the would-be caps): min(s, capS, skS)
   function cappedRegionMax(ww, rb, seedRoot, mark, z) {
      var label = z.label, s = z.s, capS = z.capS, capM = z.capM, best = -Infinity;
      for (var jj = rb.y0; jj <= rb.y1; jj++)
         for (var ii = rb.x0; ii <= rb.x1; ii++) {
            var q = jj * ww + ii;
            if (label[q] !== seedRoot)
               continue;
            var v = s[q];
            if (capM[q] === mark && capS[q] < v)
               v = capS[q];
            if (z.skM[q] === mark && z.skS[q] < v)
               v = z.skS[q];
            if (v > best)
               best = v;
         }
      return best;
   }

   // ---------------------------------------------------------------- diffuse layer

   // Running min (isMin) or max over windows of half-size r of a line of n
   // samples, the window clipped at the ends (van Herk / Gil-Werman: the line
   // is padded with r neutral samples on both sides and cut into blocks of
   // 2r + 1; out[i] = op(suffix of i's block, prefix of (i + 2r)'s block)).
   function lineExtreme(line, n, r, isMin, lb, out) {
      var k = 2 * r + 1, m = n + 2 * r, P = lb.P, g = lb.g, h = lb.h, t, s0, e, v, i;
      var pad = isMin ? Infinity : -Infinity;
      for (t = 0; t < r; t++) {
         P[t] = pad;
         P[n + r + t] = pad;
      }
      for (t = 0; t < n; t++)
         P[t + r] = line[t];
      // prefix (g) and suffix (h) extremes inside blocks of k samples
      for (s0 = 0; s0 < m; s0 += k) {
         e = s0 + k < m ? s0 + k : m;
         v = P[s0];
         g[s0] = v;
         if (isMin) {
            for (t = s0 + 1; t < e; t++) { if (P[t] < v) v = P[t]; g[t] = v; }
            v = P[e - 1];
            h[e - 1] = v;
            for (t = e - 2; t >= s0; t--) { if (P[t] < v) v = P[t]; h[t] = v; }
         } else {
            for (t = s0 + 1; t < e; t++) { if (P[t] > v) v = P[t]; g[t] = v; }
            v = P[e - 1];
            h[e - 1] = v;
            for (t = e - 2; t >= s0; t--) { if (P[t] > v) v = P[t]; h[t] = v; }
         }
      }
      var o = 2 * r;
      if (isMin)
         for (i = 0; i < n; i++) out[i] = h[i] < g[i + o] ? h[i] : g[i + o];
      else
         for (i = 0; i < n; i++) out[i] = h[i] > g[i + o] ? h[i] : g[i + o];
   }

   // Box mean over windows of half-size r, clipped at the ends (mean over the
   // samples inside).
   function lineBox(line, n, r, lb, out) {
      var cs = lb.cs;
      cs[0] = 0;
      for (var t = 0; t < n; t++)
         cs[t + 1] = cs[t] + line[t];
      for (var i = 0; i < n; i++) {
         var a = i - r < 0 ? 0 : i - r, b = i + r + 1 > n ? n : i + r + 1;
         out[i] = (cs[b] - cs[a]) / (b - a);
      }
   }

   var COL_BLOCK = 32;
   var DOME_BOUNDARY_MAX = 256;   // inverseLayer step 2c: boundary points of one dome used at most

   // One separable pass: kind "min" | "max" | "box", rows (src -> dst) then
   // columns (dst -> src): the result ends in src. Columns are processed in
   // blocks of COL_BLOCK through a column-major tile (contiguous row reads).
   function separablePass(src, dst, width, height, r, kind, lb) {
      var line = lb.line, out = lb.out, tile = lb.tile, i, j, c, base;
      for (j = 0; j < height; j++) {
         base = j * width;
         for (i = 0; i < width; i++)
            line[i] = src[base + i];
         if (kind === "box")
            lineBox(line, width, r, lb, out);
         else
            lineExtreme(line, width, r, kind === "min", lb, out);
         for (i = 0; i < width; i++)
            dst[base + i] = out[i];
      }
      for (var c0 = 0; c0 < width; c0 += COL_BLOCK) {
         var nc = c0 + COL_BLOCK <= width ? COL_BLOCK : width - c0;
         for (j = 0; j < height; j++) {
            base = j * width + c0;
            for (c = 0; c < nc; c++)
               tile[c * height + j] = dst[base + c];
         }
         for (c = 0; c < nc; c++) {
            var col = tile.subarray(c * height, (c + 1) * height);
            if (kind === "box")
               lineBox(col, height, r, lb, out);
            else
               lineExtreme(col, height, r, kind === "min", lb, out);
            for (j = 0; j < height; j++)
               col[j] = out[j];
         }
         for (j = 0; j < height; j++) {
            base = j * width + c0;
            for (c = 0; c < nc; c++)
               src[base + c] = tile[c * height + j];
         }
      }
   }

   // Measured extent of a bright star for diffuseLayer step 2b: azimuthal median
   // profile m(k) of s (A, before invalid marking) in 1-px rings d in [k, k + 1)
   // out to the range end kEnd, leaving out basic-disc pixels and non-finite
   // values (extentProfile). The range starts at DIFFUSE_EXTENT_MAX * r_cut and
   // doubles, up to DIFFUSE_EXTENT_CAP_PX, while the profile is still falling at
   // its end (the median of its last b rings more than DIFFUSE_EXTENT_SIGMA below
   // the median of the b rings before them, b = max(r_cut, range / 10)) or no
   // extent was found:
   // an r_cut extrapolated far below the star's real size still reaches the end
   // of its wings, and a star on a flat plateau keeps the plateau's level as its
   // far level. Returns { rExt, mFar, hitEnd, range }; hitEnd: no extent found,
   // or still falling at the cap.
   function starExtent(A, basic, width, height, x, y, rc, p, sigma, lb) {
      var kEnd = Math.max(1, Math.ceil(p.DIFFUSE_EXTENT_MAX * rc)), cap = Math.max(kEnd, Math.ceil(p.DIFFUSE_EXTENT_CAP_PX));
      for (;;) {
         var e = extentProfile(A, basic, width, height, x, y, rc, p, sigma, lb, kEnd);
         var falling = e.hitEnd || e.mPrev - e.mLast > p.DIFFUSE_EXTENT_SIGMA * sigma;
         if (!falling || kEnd >= cap) {
            e.hitEnd = falling;
            e.range = kEnd;
            return e;
         }
         kEnd = Math.min(cap, 2 * kEnd);
      }
   }

   function extentProfile(A, basic, width, height, x, y, rc, p, sigma, lb, kEnd) {
      var cnt = new Int32Array(kEnd + 1), i, j, k, q;
      var j0 = Math.max(0, Math.floor(y - kEnd)), j1 = Math.min(height - 1, Math.ceil(y + kEnd));
      var i0 = Math.max(0, Math.floor(x - kEnd)), i1 = Math.min(width - 1, Math.ceil(x + kEnd));
      for (j = j0; j <= j1; j++)
         for (i = i0; i <= i1; i++) {
            k = Math.floor(Math.sqrt((i + 0.5 - x) * (i + 0.5 - x) + (j + 0.5 - y) * (j + 0.5 - y)));
            q = j * width + i;
            if (k < kEnd && basic[q] === 0 && A[q] !== Infinity)
               cnt[k + 1]++;
         }
      for (k = 1; k <= kEnd; k++)
         cnt[k] += cnt[k - 1];
      var total = cnt[kEnd];
      if (!lb.ext || lb.ext.length < total)
         lb.ext = new Float64Array(Math.max(total, 1024));
      var vals = lb.ext, fill = new Int32Array(kEnd);
      for (j = j0; j <= j1; j++)
         for (i = i0; i <= i1; i++) {
            k = Math.floor(Math.sqrt((i + 0.5 - x) * (i + 0.5 - x) + (j + 0.5 - y) * (j + 0.5 - y)));
            q = j * width + i;
            if (k < kEnd && basic[q] === 0 && A[q] !== Infinity)
               vals[cnt[k] + fill[k]++] = A[q];
         }
      var m = new Float64Array(kEnd);
      for (k = 0; k < kEnd; k++) {
         var n = cnt[k + 1] - cnt[k];
         if (n === 0) {
            m[k] = NaN;
            continue;
         }
         m[k] = selectMedian(vals.subarray(cnt[k], cnt[k + 1]), n);
      }
      // m_far = median of m over the last ceil(r_cut) rings; for the growth test (starExtent) m_last
      // and m_prev = medians over the last b rings and the b rings before them, b = max(ceil(r_cut),
      // ceil(kEnd / 10)) (NaN when empty)
      var rcI = Math.max(1, Math.ceil(rc)), bI = Math.max(rcI, Math.ceil(kEnd / 10)), far = [], last = [], prev = [];
      for (k = Math.max(0, kEnd - 2 * bI); k < kEnd; k++) {
         if (m[k] !== m[k])
            continue;
         if (k >= kEnd - rcI)
            far.push(m[k]);
         (k >= kEnd - bI ? last : prev).push(m[k]);
      }
      var mFar = far.length ? medianOf(far) : 0, mPrev = prev.length ? medianOf(prev) : NaN, mLast = last.length ? medianOf(last) : NaN;
      var lim = mFar + p.DIFFUSE_EXTENT_SIGMA * sigma, span = Math.ceil(rc / 2);
      for (k = Math.ceil(p.DIFFUSE_STAR_FACTOR * rc); k < kEnd; k++) {
         if (!(m[k] <= lim))
            continue;
         var stays = true;
         for (var u = k + 1; u <= k + span && u < kEnd; u++)
            if (m[u] === m[u] && m[u] > lim) {
               stays = false;
               break;
            }
         if (stays)
            return { rExt: k, mFar: mFar, mPrev: mPrev, mLast: mLast, hitEnd: false };
      }
      return { rExt: kEnd, mFar: mFar, mPrev: mPrev, mLast: mLast, hitEnd: true };
   }

   // Input checks shared by diffuseLayer and inverseLayer; returns { p, sc, nPix }.
   function layerSetup(name, original, starless, width, height, sigma, options, keys, inverse) {
      for (var ok in options)
         if (Object.prototype.hasOwnProperty.call(options, ok) && keys.indexOf(ok) < 0)
            throw new Error(name + ": unknown option '" + ok + "'");
      var p = restoreParams(options.overrides);
      checkFrame(name, width, height);
      var nPix = width * height;
      checkPixels(name, "original", original, nPix);
      checkPixels(name, "starless", starless, nPix);
      if (!(sigma > 0) || !isFinite(sigma))
         throw new Error(name + ": bad sigma " + sigma);
      var hasStars = options.stars && options.stars.length > 0;
      if (hasStars && !options.starModel)
         throw new Error(name + ": stars need options.starModel (starRadiusModel)");
      var img = { original: original, starless: starless, width: width, height: height, sigma: sigma };
      return { p: p, sc: compileStars(hasStars ? options.stars : null, hasStars ? options.starModel : null, p, img, inverse ? p.INVERSE_LIST_MIN_RCUT_PX : 0), nPix: nPix };
   }

   // s = 3x3 box mean of S = original - starless (frame edges replicated), row by row through
   // 3 row buffers: emit(j, row) receives row j of s (one Float64Array, reused for every row).
   function boxMeanRows(original, starless, width, height, emit) {
      var rs3 = [new Float64Array(width), new Float64Array(width), new Float64Array(width)], row = new Float64Array(width);
      var rowSum = function (jr, buf) {
         var b0 = jr * width;
         for (var ii = 0; ii < width; ii++) {
            var l = ii > 0 ? ii - 1 : 0, rr = ii < width - 1 ? ii + 1 : width - 1;
            buf[ii] = (original[b0 + l] - starless[b0 + l]) + (original[b0 + ii] - starless[b0 + ii]) + (original[b0 + rr] - starless[b0 + rr]);
         }
      };
      for (var j = 0; j < height; j++) {
         rowSum(j > 0 ? j - 1 : 0, rs3[0]);
         rowSum(j, rs3[1]);
         rowSum(j < height - 1 ? j + 1 : height - 1, rs3[2]);
         for (var i = 0; i < width; i++)
            row[i] = (rs3[0][i] + rs3[1][i] + rs3[2][i]) / 9;
         emit(j, row);
      }
   }

   // Steps 1 - 3 of diffuseLayer, shared with inverseLayer: the smooth, non-stellar level of
   // s with opening half-size R px. Returns { A (Float32, the level, >= 0), extents, invalid,
   // rInv, Rg, Rbg, lb }. discMask (Uint8Array or null) gets 1 inside every star's invalid disc.
   // sFull (Float32Array or null): s already computed by the caller (NaN where not finite).
   // erosionOnly: return after the erosion (Eg, binned), with Tg and the box-averaged valid
   // fraction of the guard (guard, null when DIFFUSE_MIN_VALID is 0).
   function smoothLevel(original, starless, width, height, sigma, sc, p, R, discMask, keepOpening, erosionOnly, sFull) {
      var nPix = width * height, i, j, q, t;
      // the opening and the blurs run on a 2x2-binned grid: half-sizes in bins
      var Rg = Math.round(R / 2), Rbg = Math.floor(Math.floor(R / 2) / 2);
      var bw = Math.ceil(width / 2), bh = Math.ceil(height / 2), nb = bw * bh;
      var L = Math.max(bw, bh) + 2 * Rg + 2;
      var lb = { line: new Float64Array(L), out: new Float64Array(L), P: new Float64Array(L), g: new Float64Array(L), h: new Float64Array(L),
         cs: new Float64Array(L + 1), tile: new Float64Array(COL_BLOCK * bh) };
      var A = new Float32Array(nPix), Bg = new Float32Array(nb), Tg = new Float32Array(nb);

      // 1 s = 3x3 box mean of S (frame edges replicated)
      if (sFull)
         for (q = 0; q < nPix; q++)
            A[q] = sFull[q] === sFull[q] ? sFull[q] : Infinity;   // NaN -> invalid
      else
         boxMeanRows(original, starless, width, height, function (jr, row) {
            var mid = jr * width;
            for (var ii = 0; ii < width; ii++) {
               var v = row[ii];
               A[mid + ii] = v === v ? v : Infinity;   // NaN -> invalid
            }
         });
      // 2a basic discs (DIFFUSE_STAR_FACTOR * r_cut) of all listed stars, as a mask
      var basic = sc.n > 0 ? new Uint8Array(nPix) : null, rInv = [], extents = [];
      for (t = 0; t < sc.n; t++) {
         var rb0 = p.DIFFUSE_STAR_FACTOR * sc.rCut[t], bx0 = sc.x[t], by0 = sc.y[t];
         rInv.push(rb0);
         for (j = Math.max(0, Math.floor(by0 - rb0 - 0.5)); j <= Math.min(height - 1, Math.ceil(by0 + rb0)); j++)
            for (i = Math.max(0, Math.floor(bx0 - rb0 - 0.5)); i <= Math.min(width - 1, Math.ceil(bx0 + rb0)); i++) {
               var bdx = i + 0.5 - bx0, bdy = j + 0.5 - by0;
               if (bdx * bdx + bdy * bdy <= rb0 * rb0)
                  basic[j * width + i] = 1;
            }
      }
      // 2b measured extent of bright stars (r_cut >= DIFFUSE_BRIGHT_RCUT_PX): azimuthal median
      // profile m(k) of s in 1-px rings (d in [k, k + 1)) out to DIFFUSE_EXTENT_MAX * r_cut,
      // leaving out the pixels of basic discs; m_far = median of m over the last r_cut of the
      // range; r_ext = the smallest ring k >= DIFFUSE_STAR_FACTOR * r_cut with m <= m_far +
      // DIFFUSE_EXTENT_SIGMA * sigma there and on the next r_cut / 2 rings (rings without
      // pixels are skipped); none -> the range end. Invalid disc: max(basic, MARGIN * r_ext).
      for (t = 0; t < sc.n; t++) {
         var rcx = sc.rCut[t];
         if (sc.extent[t] !== 1)
            continue;
         var ext = starExtent(A, basic, width, height, sc.x[t], sc.y[t], rcx, p, sigma, lb);
         if (p.DIFFUSE_EXTENT_MARGIN * ext.rExt > rInv[t])
            rInv[t] = p.DIFFUSE_EXTENT_MARGIN * ext.rExt;
         extents.push({ x: sc.x[t], y: sc.y[t], mag: sc.mag[t], rCut: rcx, rExt: ext.rExt, range: ext.range, mFarSigma: ext.mFar / sigma, hitEnd: ext.hitEnd, rInvalid: rInv[t] });
      }
      basic = null;
      // 2c invalid: within the star's invalid disc
      var invalid = 0;
      for (t = 0; t < sc.n; t++) {
         var ri = rInv[t], sx = sc.x[t], sy = sc.y[t];
         var j0 = Math.max(0, Math.floor(sy - ri - 0.5)), j1 = Math.min(height - 1, Math.ceil(sy + ri));
         var i0 = Math.max(0, Math.floor(sx - ri - 0.5)), i1 = Math.min(width - 1, Math.ceil(sx + ri));
         for (j = j0; j <= j1; j++)
            for (i = i0; i <= i1; i++) {
               var ddx = i + 0.5 - sx, ddy = j + 0.5 - sy;
               if (ddx * ddx + ddy * ddy > ri * ri)
                  continue;
               if (discMask !== null)
                  discMask[j * width + i] = 1;
               if (A[j * width + i] !== Infinity) {
                  A[j * width + i] = Infinity;
                  invalid++;
               }
            }
      }
      // 3 opening on the 2x2-binned grid: a bin holds the MINIMUM of its valid pixels (+Infinity
      // when none), so the erosion stays a minimum over valid pixels; erosion (none valid -> 0),
      // dilation, two box blurs; then bilinear back to full resolution and clamp >= 0
      // valid-fraction guard (DIFFUSE_MIN_VALID > 0; default 0.1): Vg = fraction of valid pixels
      // per bin, box-averaged over the erosion window; a window below the fraction gives 0, so
      // a few valid pixels at the edge of a large invalid disc (the corner of the square window)
      // cannot carry a narrow bright source (a spike) through the opening
      var Vg = p.DIFFUSE_MIN_VALID > 0 ? new Float32Array(nb) : null;
      for (var J = 0; J < bh; J++)
         for (var I = 0; I < bw; I++) {
            var mn = Infinity, nva = 0, nal = 0;
            for (var dj2 = 0; dj2 < 2; dj2++) {
               var jy = 2 * J + dj2;
               if (jy >= height)
                  continue;
               for (var di2 = 0; di2 < 2; di2++) {
                  var ix = 2 * I + di2;
                  if (ix >= width)
                     continue;
                  var av = A[jy * width + ix];
                  nal++;
                  if (av !== Infinity)
                     nva++;
                  if (av < mn)
                     mn = av;
               }
            }
            Bg[J * bw + I] = mn;
            if (Vg !== null)
               Vg[J * bw + I] = nva / nal;
         }
      if (Vg !== null)
         separablePass(Vg, Tg, bw, bh, Rg, "box", lb);
      separablePass(Bg, Tg, bw, bh, Rg, "min", lb);
      for (q = 0; q < nb; q++)
         if (Bg[q] === Infinity || (Vg !== null && Vg[q] < p.DIFFUSE_MIN_VALID))
            Bg[q] = 0;
      var guard = Vg;
      Vg = null;
      // inverseLayer with INVERSE_RECONSTRUCT 1 needs only the erosion (its reconstruction marker)
      if (erosionOnly)
         return { A: A, Eg: Bg, Tg: Tg, guard: guard, bw: bw, bh: bh, extents: extents, invalid: invalid, rInv: rInv, Rg: Rg, Rbg: Rbg, lb: lb };
      separablePass(Bg, Tg, bw, bh, Rg, "max", lb);
      guard = null;
      // the opening before the blurs, on the binned grid (inverseLayer with INVERSE_E_FROM_OPENING 1)
      var Og = keepOpening ? Float32Array.from(Bg) : null;
      if (Rbg > 0) {
         separablePass(Bg, Tg, bw, bh, Rbg, "box", lb);
         separablePass(Bg, Tg, bw, bh, Rbg, "box", lb);
      }
      // bin (I, J) has its centre at full-resolution coordinates (2I + 1, 2J + 1)
      for (j = 0; j < height; j++) {
         var vy = (j - 0.5) / 2, Jy0 = Math.floor(vy), fy = vy - Jy0;
         var Ja = Jy0 < 0 ? 0 : (Jy0 >= bh ? bh - 1 : Jy0), Jb = Jy0 + 1 < 0 ? 0 : (Jy0 + 1 >= bh ? bh - 1 : Jy0 + 1);
         for (i = 0; i < width; i++) {
            var vx = (i - 0.5) / 2, Ix0 = Math.floor(vx), fx = vx - Ix0;
            var Ia = Ix0 < 0 ? 0 : (Ix0 >= bw ? bw - 1 : Ix0), Ib = Ix0 + 1 < 0 ? 0 : (Ix0 + 1 >= bw ? bw - 1 : Ix0 + 1);
            var val = (1 - fy) * ((1 - fx) * Bg[Ja * bw + Ia] + fx * Bg[Ja * bw + Ib]) + fy * ((1 - fx) * Bg[Jb * bw + Ia] + fx * Bg[Jb * bw + Ib]);
            A[j * width + i] = val > 0 ? val : 0;
         }
      }
      return { A: A, Og: Og, bw: bw, bh: bh, extents: extents, invalid: invalid, rInv: rInv, Rg: Rg, Rbg: Rbg, lb: lb };
   }

   // index and weight tables for the bilinear upsampling of a 2x2-binned grid (bw x bh) to width x
   // height, bin (I, J) centred at (2I + 1, 2J + 1), edges clamped: per column the bins cIa, cIb and
   // weight cfx; per row the row offsets rA, rB (J * bw) and weight rfy
   function upsampleTables(bw, bh, width, height) {
      var t = { cIa: new Int32Array(width), cIb: new Int32Array(width), cfx: new Float64Array(width),
         rA: new Int32Array(height), rB: new Int32Array(height), rfy: new Float64Array(height) };
      for (var i = 0; i < width; i++) {
         var vx = (i - 0.5) / 2, Ix0 = Math.floor(vx);
         t.cfx[i] = vx - Ix0;
         t.cIa[i] = Ix0 < 0 ? 0 : (Ix0 >= bw ? bw - 1 : Ix0);
         t.cIb[i] = Ix0 + 1 < 0 ? 0 : (Ix0 + 1 >= bw ? bw - 1 : Ix0 + 1);
      }
      for (var j = 0; j < height; j++) {
         var vy = (j - 0.5) / 2, Jy0 = Math.floor(vy);
         t.rfy[j] = vy - Jy0;
         t.rA[j] = (Jy0 < 0 ? 0 : (Jy0 >= bh ? bh - 1 : Jy0)) * bw;
         t.rB[j] = (Jy0 + 1 < 0 ? 0 : (Jy0 + 1 >= bh ? bh - 1 : Jy0 + 1)) * bw;
      }
      return t;
   }

   // bilinear value at full-resolution pixel (i, j) of a 2x2-binned grid G (bw x bh), bin
   // (I, J) centred at (2I + 1, 2J + 1), edges clamped: the upsampling of smoothLevel step 3
   function binnedAt(G, bw, bh, i, j) {
      var vy = (j - 0.5) / 2, Jy0 = Math.floor(vy), fy = vy - Jy0;
      var Ja = Jy0 < 0 ? 0 : (Jy0 >= bh ? bh - 1 : Jy0), Jb = Jy0 + 1 < 0 ? 0 : (Jy0 + 1 >= bh ? bh - 1 : Jy0 + 1);
      var vx = (i - 0.5) / 2, Ix0 = Math.floor(vx), fx = vx - Ix0;
      var Ia = Ix0 < 0 ? 0 : (Ix0 >= bw ? bw - 1 : Ix0), Ib = Ix0 + 1 < 0 ? 0 : (Ix0 + 1 >= bw ? bw - 1 : Ix0 + 1);
      return (1 - fy) * ((1 - fx) * G[Ja * bw + Ia] + fx * G[Ja * bw + Ib]) + fy * ((1 - fx) * G[Jb * bw + Ia] + fx * G[Jb * bw + Ib]);
   }

   function diffuseLayer(original, starless, width, height, sigma, options) {
      options = options || {};
      var su = layerSetup("diffuseLayer", original, starless, width, height, sigma, options, ["overrides", "stars", "starModel"]);
      var p = su.p, sc = su.sc, nPix = su.nPix, i, j, q, t;
      // 1 - 3: smooth level with opening half-size DIFFUSE_OPEN_PX
      var sm = smoothLevel(original, starless, width, height, sigma, sc, p, p.DIFFUSE_OPEN_PX, null, false, false, null);
      var A = sm.A, lb = sm.lb;
      // 4 (off unless DIFFUSE_LEVEL_CAP 1) bright-star level caps: L_k = median of the result over
      // [F, F + 1] * r_cut, limit inside F * r_cut (all levels taken before any cap is applied)
      var caps = [];
      for (t = 0; t < sc.n && p.DIFFUSE_LEVEL_CAP === 1; t++) {
         var rc = sc.rCut[t];
         if (!(rc >= p.DIFFUSE_BRIGHT_RCUT_PX))
            continue;
         var ra = p.DIFFUSE_BRIGHT_FACTOR * rc, rb2 = (p.DIFFUSE_BRIGHT_FACTOR + 1) * rc, nv = 0;
         var bx = sc.x[t], by = sc.y[t];
         var need = Math.ceil(Math.PI * (rb2 + 2) * (rb2 + 2));
         if (!lb.vals || lb.vals.length < need)
            lb.vals = new Float64Array(need);
         var vals = lb.vals;
         for (j = Math.max(0, Math.floor(by - rb2 - 0.5)); j <= Math.min(height - 1, Math.ceil(by + rb2)); j++)
            for (i = Math.max(0, Math.floor(bx - rb2 - 0.5)); i <= Math.min(width - 1, Math.ceil(bx + rb2)); i++) {
               var d2 = (i + 0.5 - bx) * (i + 0.5 - bx) + (j + 0.5 - by) * (j + 0.5 - by);
               if (d2 >= ra * ra && d2 <= rb2 * rb2)
                  vals[nv++] = A[j * width + i];
            }
         var used = vals.subarray(0, nv);
         used.sort();
         caps.push({ t: t, r: ra, L: nv ? medianOfSorted(used, nv) : 0 });
      }
      for (var c = 0; c < caps.length; c++) {
         var cp = caps[c], cx = sc.x[cp.t], cy = sc.y[cp.t], r2 = cp.r * cp.r;
         for (j = Math.max(0, Math.floor(cy - cp.r - 0.5)); j <= Math.min(height - 1, Math.ceil(cy + cp.r)); j++)
            for (i = Math.max(0, Math.floor(cx - cp.r - 0.5)); i <= Math.min(width - 1, Math.ceil(cx + cp.r)); i++) {
               var e2 = (i + 0.5 - cx) * (i + 0.5 - cx) + (j + 0.5 - cy) * (j + 0.5 - cy);
               if (e2 < r2 && A[j * width + i] > cp.L)
                  A[j * width + i] = cp.L;
            }
      }
      // 5 compact support
      var lim = p.DIFFUSE_MIN_SIGMA * sigma, support = 0, mx = 0, mq = -1;
      for (q = 0; q < nPix; q++) {
         if (A[q] < lim)
            A[q] = 0;
         else {
            support++;
            if (A[q] > mx) {
               mx = A[q];
               mq = q;
            }
         }
      }
      var capRows = [];
      for (c = 0; c < caps.length; c++)
         capRows.push({ x: sc.x[caps[c].t], y: sc.y[caps[c].t], mag: sc.mag[caps[c].t], rCut: sc.rCut[caps[c].t], levelSigma: caps[c].L / sigma });
      return {
         layer: A,
         stats: {
            starsInput: sc.input, starsInvalid: sc.invalid, starsNotInImage: sc.notInImage, starsMasked: sc.n, invalidPx: sm.invalid, openBins: sm.Rg, blurBins: sm.Rbg,
            extents: sm.extents, brightCaps: capRows, supportPx: support, fraction: support / nPix,
            maxSigma: mx / sigma, maxX: mq >= 0 ? mq % width : null, maxY: mq >= 0 ? Math.floor(mq / width) : null
         }
      };
   }

   // Inverse scheme: keep the original everywhere and take from StarNet only the stars.
   function inverseLayer(original, starless, width, height, sigma, options) {
      options = options || {};
      var su = layerSetup("inverseLayer", original, starless, width, height, sigma, options, ["overrides", "stars", "starModel", "returnParts"], true);
      var p = su.p, sc = su.sc, nPix = su.nPix, i, j, q;
      var rec = p.INVERSE_RECONSTRUCT === 1, fromOpen = !rec && p.INVERSE_E_FROM_OPENING === 1;
      var tm = {}, tPrev = Date.now();
      var lap = function (name) {
         var tNow = Date.now();
         tm[name] = tNow - tPrev;
         tPrev = tNow;
      };
      // flags: 1 = inside a listed star's invalid disc, 2 = s not finite; both force w = 1
      var flags = new Uint8Array(nPix);
      // 1: s at full resolution (NaN where not finite until smoothLevel has used it); it becomes
      // the output layer in step 4
      var s = new Float32Array(nPix);
      boxMeanRows(original, starless, width, height, function (jr, row) {
         var b0 = jr * width;
         for (var ii = 0; ii < width; ii++) {
            var v0 = row[ii];
            s[b0 + ii] = (v0 === Infinity || v0 === -Infinity) ? NaN : v0;
         }
      });
      lap("s");
      // 2: B. INVERSE_RECONSTRUCT 0: the opening + blurs pipeline. 1 with INVERSE_TWO_STAGE 0:
      // reconstruction of the erosion of s under s. 1 with INVERSE_TWO_STAGE 1: B = O + rec(r), O the
      // plain opening of s, r = s - O, rec(r) the reconstruction of the erosion of r under r.
      var two = rec && p.INVERSE_TWO_STAGE === 1;
      var sm = smoothLevel(original, starless, width, height, sigma, sc, p, p.INVERSE_OPEN_PX, flags, fromOpen, rec, s);
      var B = sm.A, Og = fromOpen ? sm.Og : null;
      lap(rec ? "erosion" : "smoothLevel");
      // s not finite -> 0, flagged. The reconstruction mask (s, or r with two stages) is floored to
      // multiples of INVERSE_S_STEP * sigma: the reconstruction then stops re-raising pixels by
      // amounts below the step (the noise case); E stays exactly 0 outside domes and is off by less
      // than one step inside them.
      var dq = rec && p.INVERSE_S_STEP > 0 ? p.INVERSE_S_STEP * sigma : 0, dqS = two ? 0 : dq;
      for (q = 0; q < nPix; q++) {
         var v1 = s[q];
         if (v1 !== v1) {
            s[q] = 0;
            flags[q] |= 2;
         } else if (dqS > 0)
            s[q] = Math.floor(v1 / dqS) * dqS;
      }
      lap("quantize");
      if (rec) {
         // bilinear from the 2x2-binned grid: bin (I, J) centred at (2I + 1, 2J + 1), edges clamped
         var bw = sm.bw, bh = sm.bh, up = upsampleTables(bw, bh, width, height);
         var cIa = up.cIa, cIb = up.cIb, cfx = up.cfx, ra, rb, fy, fx;
         var J = B, M = s, Eg;
         if (two) {
            // O = the plain opening of s at FULL resolution, in place in A (s with +Infinity where
            // invalid): erosion (minimum over valid pixels of the (2 INVERSE_OPEN_PX + 1)^2 window;
            // none valid -> 0; the valid-fraction guard of the bin -> 0), then dilation. On a
            // linear slope the opening is exact, so r = s - O is 0 there.
            var R = sm.A, G = sm.Eg, gd = sm.guard, Rf = p.INVERSE_OPEN_PX, Lf = Math.max(width, height) + 2 * Rf + 2;
            var lbF = { line: new Float64Array(Lf), out: new Float64Array(Lf), P: new Float64Array(Lf), g: new Float64Array(Lf), h: new Float64Array(Lf),
               cs: new Float64Array(Lf + 1), tile: new Float64Array(COL_BLOCK * height) };
            separablePass(R, R, width, height, Rf, "min", lbF);
            for (j = 0; j < height; j++)
               for (i = 0; i < width; i++) {
                  q = j * width + i;
                  if (R[q] === Infinity || (gd !== null && gd[(j >> 1) * bw + (i >> 1)] < p.DIFFUSE_MIN_VALID))
                     R[q] = 0;
               }
            separablePass(R, R, width, height, Rf, "max", lbF);
            lbF = null;
            lap("opening");
            // r = s - O (O clipped to <= s), floored to the step, in place
            for (q = 0; q < nPix; q++) {
               var rv = R[q] < s[q] ? s[q] - R[q] : 0;
               R[q] = dq > 0 ? Math.floor(rv / dq) * dq : rv;
            }
            lap("residual");
            // erosion of r with the same window and valid pixels (flags 0) and the same guard
            for (var Jb = 0; Jb < bh; Jb++)
               for (var Ib = 0; Ib < bw; Ib++) {
                  var mn = Infinity;
                  for (var dj2 = 0; dj2 < 2; dj2++) {
                     var jy = 2 * Jb + dj2;
                     if (jy >= height)
                        continue;
                     for (var di2 = 0; di2 < 2; di2++) {
                        var ix = 2 * Ib + di2;
                        if (ix < width && flags[jy * width + ix] === 0 && R[jy * width + ix] < mn)
                           mn = R[jy * width + ix];
                     }
                  }
                  G[Jb * bw + Ib] = mn;
               }
            separablePass(G, sm.Tg, bw, bh, sm.Rg, "min", sm.lb);
            for (q = 0; q < bw * bh; q++)
               if (G[q] === Infinity || (gd !== null && gd[q] < p.DIFFUSE_MIN_VALID))
                  G[q] = 0;
            sm.Tg = null;
            sm.guard = null;
            gd = null;
            Eg = G;
            J = new Float32Array(nPix);
            M = R;
            lap("erosion2");
         } else
            Eg = sm.Eg;
         sm.Eg = null;
         sm.Og = null;
         // marker: the erosion bilinear to full resolution, 0 inside invalid discs, clipped to <= the mask
         for (j = 0; j < height; j++) {
            ra = up.rA[j];
            rb = up.rB[j];
            fy = up.rfy[j];
            for (i = 0; i < width; i++) {
               q = j * width + i;
               fx = cfx[i];
               var mk = (flags[q] & 1) ? 0 : (1 - fy) * ((1 - fx) * Eg[ra + cIa[i]] + fx * Eg[ra + cIb[i]]) + fy * ((1 - fx) * Eg[rb + cIa[i]] + fx * Eg[rb + cIb[i]]);
               J[q] = mk < M[q] ? mk : M[q];
            }
         }
         Eg = null;
         lap("marker");
         tm.queued = reconstructByDilation(J, M, width, height);
         lap("reconstruct");
         if (two) {
            // B = O + rec(r) = s - E with E = r - rec(r) >= 0 (so B <= s; B == s outside domes)
            for (q = 0; q < nPix; q++) {
               var ev = M[q] - J[q];
               J[q] = ev > 0 ? s[q] - ev : s[q];
            }
            B = J;
            sm.A = null;
            M = null;
            lap("smooth");
         }
      }
      // 2b (INVERSE_DISC_FILL 1): B inside every listed star's invalid disc interpolated from the ring
      // around it: ring = pixels at distance (r_inv, r_inv + INVERSE_DISC_RING_PX] in no invalid disc,
      // their B (dome-free) summarised by INVERSE_DISC_SECTORS angular sectors (median; empty sectors
      // interpolated from their neighbours by angle; no ring pixel at all -> 0); inside the disc
      // B(p) = inverse-distance-squared weighted mean of the sector values (distance from p to the
      // sector's ring point at r_inv + ring / 2), limited to <= s(p). Overlapping discs: the minimum.
      var discFilled = 0, discEmpty = 0;
      if (p.INVERSE_DISC_FILL === 1 && sc.n > 0) {
         var nS = p.INVERSE_DISC_SECTORS, ringW = p.INVERSE_DISC_RING_PX, TWO_PI = 2 * Math.PI;
         var secV = new Float64Array(nS), secN = new Int32Array(nS), secOff = new Int32Array(nS + 1), secAt = new Int32Array(nS);
         var secX = new Float64Array(nS), secY = new Float64Array(nS), have = new Uint8Array(nS), rbuf = new Float64Array(1024);
         var sectorOf = function (dx, dy) {
            var kk = Math.floor((Math.atan2(dy, dx) + Math.PI) / TWO_PI * nS);
            return kk >= nS ? nS - 1 : (kk < 0 ? 0 : kk);
         };
         for (var t = 0; t < sc.n; t++) {
            var ri = sm.rInv[t], sx = sc.x[t], sy = sc.y[t], ro = ri + ringW, k2;
            if (!(ri > 0))
               continue;
            var j0 = Math.max(0, Math.floor(sy - ro - 0.5)), j1 = Math.min(height - 1, Math.ceil(sy + ro));
            var i0 = Math.max(0, Math.floor(sx - ro - 0.5)), i1 = Math.min(width - 1, Math.ceil(sx + ro));
            for (k2 = 0; k2 < nS; k2++)
               secN[k2] = 0;
            for (j = j0; j <= j1; j++)
               for (i = i0; i <= i1; i++) {
                  var dx = i + 0.5 - sx, dy = j + 0.5 - sy, d2 = dx * dx + dy * dy;
                  if (d2 <= ri * ri || d2 > ro * ro || (flags[j * width + i] & 1))
                     continue;
                  secN[sectorOf(dx, dy)]++;
               }
            secOff[0] = 0;
            for (k2 = 0; k2 < nS; k2++) {
               secOff[k2 + 1] = secOff[k2] + secN[k2];
               secAt[k2] = 0;
            }
            if (rbuf.length < secOff[nS])
               rbuf = new Float64Array(secOff[nS] * 2);
            for (j = j0; j <= j1; j++)
               for (i = i0; i <= i1; i++) {
                  var ex = i + 0.5 - sx, ey = j + 0.5 - sy, e2 = ex * ex + ey * ey;
                  if (e2 <= ri * ri || e2 > ro * ro || (flags[j * width + i] & 1))
                     continue;
                  var ks = sectorOf(ex, ey);
                  rbuf[secOff[ks] + secAt[ks]++] = B[j * width + i];
               }
            var nHave = 0;
            for (k2 = 0; k2 < nS; k2++) {
               have[k2] = secN[k2] > 0 ? 1 : 0;
               if (have[k2]) {
                  secV[k2] = selectMedian(rbuf.subarray(secOff[k2], secOff[k2 + 1]), secN[k2]);
                  nHave++;
               }
            }
            if (nHave > 0 && nHave < nS)
               for (k2 = 0; k2 < nS; k2++) {
                  if (have[k2])
                     continue;
                  var da = 1, db = 1;
                  while (!have[(k2 - da + nS) % nS])
                     da++;
                  while (!have[(k2 + db) % nS])
                     db++;
                  secV[k2] = (secV[(k2 - da + nS) % nS] * db + secV[(k2 + db) % nS] * da) / (da + db);
               }
            for (k2 = 0; k2 < nS; k2++) {
               var ang = -Math.PI + (k2 + 0.5) * TWO_PI / nS, rr = ri + ringW / 2;
               secX[k2] = sx + rr * Math.cos(ang);
               secY[k2] = sy + rr * Math.sin(ang);
            }
            if (nHave === 0)
               discEmpty++;
            discFilled++;
            var dj0 = Math.max(0, Math.floor(sy - ri - 0.5)), dj1 = Math.min(height - 1, Math.ceil(sy + ri));
            var di0 = Math.max(0, Math.floor(sx - ri - 0.5)), di1 = Math.min(width - 1, Math.ceil(sx + ri));
            for (j = dj0; j <= dj1; j++)
               for (i = di0; i <= di1; i++) {
                  var px = i + 0.5, py = j + 0.5;
                  if ((px - sx) * (px - sx) + (py - sy) * (py - sy) > ri * ri)
                     continue;
                  q = j * width + i;
                  var bv = 0;
                  if (nHave > 0) {
                     var num = 0, den = 0;
                     for (k2 = 0; k2 < nS; k2++) {
                        var wk = 1 / ((px - secX[k2]) * (px - secX[k2]) + (py - secY[k2]) * (py - secY[k2]));
                        num += wk * secV[k2];
                        den += wk;
                     }
                     bv = num / den;
                  }
                  if (bv > s[q])
                     bv = s[q];
                  if (flags[q] & 4) {
                     if (bv < B[q])
                        B[q] = bv;
                  } else {
                     B[q] = bv;
                     flags[q] |= 4;
                  }
               }
         }
         lap("discFill");
      }
      var e0 = p.INVERSE_E0 * sigma, de = (p.INVERSE_E1 - p.INVERSE_E0) * sigma;
      var nW0 = 0, nW1 = 0, nNeg = 0, nBad = 0, nonZero = 0, mx = 0, mq = -1;
      // 3: w at every pixel from E = s - B (1 where flagged), then its (2r + 1)^2 maximum (r =
      // INVERSE_W_DILATE_PX; van Herk / Gil-Werman, windows clipped at the frame edges)
      var Wt = new Float32Array(nPix), rD = p.INVERSE_W_DILATE_PX > 0 ? p.INVERSE_W_DILATE_PX : 0;
      for (j = 0; j < height; j++)
         for (i = 0; i < width; i++) {
            q = j * width + i;
            if (flags[q] !== 0)
               Wt[q] = 1;
            else {
               var ref = fromOpen ? binnedAt(Og, sm.bw, sm.bh, i, j) : B[q];
               Wt[q] = smoothstep((s[q] - ref - e0) / de);
            }
         }
      if (rD > 0) {
         var Lw = Math.max(width, height) + 2 * rD + 2;
         separablePass(Wt, Wt, width, height, rD, "max", { line: new Float64Array(Lw), out: new Float64Array(Lw), P: new Float64Array(Lw),
            g: new Float64Array(Lw), h: new Float64Array(Lw), cs: new Float64Array(Lw + 1), tile: new Float64Array(COL_BLOCK * height) });
      }
      lap("w");
      // 2c (INVERSE_DOME_FILL 1): the reconstruction fills the dome of an UNLISTED star flat at its
      // saddle level, the galaxy's level on the uphill side; inside a dome the true level is at or below
      // that, so an interpolation from the dome's surroundings can only lower B. Components = 8-connected
      // components of {w > 0} outside listed discs; for one of area <= INVERSE_DOME_MAX_PX: boundary =
      // pixels with w = 0 within INVERSE_DOME_RING_PX (Chebyshev) of it, outside listed discs, values = B
      // there (every k-th in scan order of discovery when there are more than DOME_BOUNDARY_MAX);
      // inside: B = min(B, inverse-distance-squared mean of the boundary values, s); w = max(w, w from
      // the new E). No boundary pixel: unchanged. Larger components are left as they are.
      var dome = { components: 0, filled: 0, noBoundary: 0, large: 0, largeArea: 0, largest: [] };
      if (p.INVERSE_DOME_FILL === 1) {
         var maxA = p.INVERSE_DOME_MAX_PX, rrD = p.INVERSE_DOME_RING_PX;
         var comp = new Int32Array(4096), stk = new Int32Array(4096), bnd = new Int32Array(4096);
         var bX = new Float64Array(DOME_BOUNDARY_MAX), bY = new Float64Array(DOME_BOUNDARY_MAX), bV = new Float64Array(DOME_BOUNDARY_MAX);
         var grow = function (a, need) {
            if (a.length >= need)
               return a;
            var b2 = new Int32Array(Math.max(need, a.length * 2));
            b2.set(a);
            return b2;
         };
         for (var q0 = 0; q0 < nPix; q0++) {
            if (!(Wt[q0] > 0) || (flags[q0] & 9))
               continue;
            var nc = 0, ns = 0, sxC = 0, syC = 0;
            stk[ns++] = q0;
            flags[q0] |= 8;
            while (ns > 0) {
               var qc = stk[--ns], ic = qc % width, jc = (qc - ic) / width;
               comp = grow(comp, nc + 1);
               comp[nc++] = qc;
               sxC += ic;
               syC += jc;
               for (var dj = -1; dj <= 1; dj++) {
                  var jn = jc + dj;
                  if (jn < 0 || jn >= height)
                     continue;
                  for (var di = -1; di <= 1; di++) {
                     var inn = ic + di;
                     if ((di === 0 && dj === 0) || inn < 0 || inn >= width)
                        continue;
                     var qn = jn * width + inn;
                     if (Wt[qn] > 0 && !(flags[qn] & 9)) {
                        flags[qn] |= 8;
                        stk = grow(stk, ns + 1);
                        stk[ns++] = qn;
                     }
                  }
               }
            }
            dome.components++;
            if (nc > maxA) {
               dome.large++;
               dome.largeArea += nc;
               dome.largest.push({ areaPx: nc, x: sxC / nc + 0.5, y: syC / nc + 0.5 });
               dome.largest.sort(function (a, b) { return b.areaPx - a.areaPx; });
               if (dome.largest.length > 5)
                  dome.largest.length = 5;
               continue;
            }
            var nbd = 0;
            for (var c = 0; c < nc; c++) {
               var qp = comp[c], ip0 = qp % width, jp0 = (qp - ip0) / width;
               for (var dj2 = -rrD; dj2 <= rrD; dj2++) {
                  var jb2 = jp0 + dj2;
                  if (jb2 < 0 || jb2 >= height)
                     continue;
                  for (var di2 = -rrD; di2 <= rrD; di2++) {
                     var ib2 = ip0 + di2;
                     if (ib2 < 0 || ib2 >= width)
                        continue;
                     var qb = jb2 * width + ib2;
                     if (Wt[qb] === 0 && !(flags[qb] & 17)) {
                        flags[qb] |= 16;
                        bnd = grow(bnd, nbd + 1);
                        bnd[nbd++] = qb;
                     }
                  }
               }
            }
            for (c = 0; c < nbd; c++)
               flags[bnd[c]] &= ~16;
            if (nbd === 0) {
               dome.noBoundary++;
               continue;
            }
            var stepB = Math.ceil(nbd / DOME_BOUNDARY_MAX), nb2 = 0;
            for (c = 0; c < nbd; c += stepB) {
               var qbb = bnd[c], ibb = qbb % width;
               bX[nb2] = ibb + 0.5;
               bY[nb2] = (qbb - ibb) / width + 0.5;
               bV[nb2] = B[qbb];
               nb2++;
            }
            for (c = 0; c < nc; c++) {
               var qf = comp[c], ifx = qf % width, px2 = ifx + 0.5, py2 = (qf - ifx) / width + 0.5, num2 = 0, den2 = 0;
               for (var t2 = 0; t2 < nb2; t2++) {
                  var ddx = px2 - bX[t2], ddy = py2 - bY[t2], wk2 = 1 / (ddx * ddx + ddy * ddy);
                  num2 += wk2 * bV[t2];
                  den2 += wk2;
               }
               var bf = num2 / den2;
               if (bf < B[qf])
                  B[qf] = bf;
               if (B[qf] > s[qf])
                  B[qf] = s[qf];
               var nw = smoothstep((s[qf] - B[qf] - e0) / de);
               if (nw > Wt[qf])
                  Wt[qf] = nw;
            }
            dome.filled++;
         }
         lap("domeFill");
      }
      // 4: the layer into s. S < 0: S (the starless image is brighter: the original back); else
      // S - w * max(S - B, 0): never above S (B follows s, the 3x3 mean, which can exceed S pixelwise);
      // with INVERSE_FLOOR 1 B is first limited to >= -max(s, 0), so the layer is in [-max(s, 0), S]
      var floorOn = p.INVERSE_FLOOR === 1, nFloor = 0, floorMax = 0;
      for (q = 0; q < nPix; q++) {
         var w = Wt[q], Sv = original[q] - starless[q], v;
         if (!(Sv === Sv) || Sv === Infinity || Sv === -Infinity) {
            // S not finite: nothing given back (the starless sample stays)
            s[q] = 0;
            Wt[q] = 1;
            nBad++;
            nW1++;
            continue;
         }
         if (Sv < 0) {
            v = Sv;
            nNeg++;
         } else {
            // INVERSE_FLOOR 1: B >= -max(s, 0) where S >= 0 (s is still the 3x3 mean here)
            if (floorOn) {
               var fl = s[q] > 0 ? -s[q] : 0;
               if (B[q] < fl) {
                  var chg = fl - B[q];
                  if (chg > floorMax)
                     floorMax = chg;
                  B[q] = fl;
                  nFloor++;
               }
            }
            var dSB = Sv - B[q];
            v = (w === 0 || !(dSB > 0)) ? Sv : (w === 1 ? B[q] : Sv - w * dSB);
         }
         s[q] = v;
         if (w === 0)
            nW0++;
         else if (w === 1)
            nW1++;
         if (s[q] !== 0) {
            nonZero++;
            if (s[q] > mx) {
               mx = s[q];
               mq = q;
            }
         }
      }
      flags = null;
      var wOut = options.returnParts ? Wt : null;
      Wt = null;
      lap("layer");
      var res = {
         layer: s,
         stats: {
            reconstruct: rec, timingMs: tm, discsFilled: discFilled, discsWithoutRing: discEmpty, domes: dome,
            floorPx: nFloor, floorMaxSigma: floorMax / sigma, starsInput: sc.input, starsInvalid: sc.invalid, starsNotInImage: sc.notInImage,
            starsBelowMinRcut: sc.belowMin, starsMasked: sc.n, invalidPx: sm.invalid, openBins: sm.Rg, blurBins: rec ? 0 : sm.Rbg,
            extents: sm.extents, wZeroPx: nW0, wPartPx: nPix - nW0 - nW1, wOnePx: nW1,
            wZeroFraction: nW0 / nPix, wPartFraction: (nPix - nW0 - nW1) / nPix, wOneFraction: nW1 / nPix,
            negativePx: nNeg, nonFinitePx: nBad, nonZeroPx: nonZero,
            maxSigma: mx / sigma, maxX: mq >= 0 ? mq % width : null, maxY: mq >= 0 ? Math.floor(mq / width) : null
         }
      };
      if (options.returnParts) {
         res.smooth = B;
         res.weight = wOut;
      }
      return res;
   }

   // Grey reconstruction by dilation of the marker J (J <= I everywhere) under the mask I,
   // 8-connected, in place in J. Vincent's hybrid algorithm (L. Vincent, IEEE Trans. Image
   // Processing 2(2), 1993): a forward and a backward raster scan, then a FIFO queue propagates
   // what the scans could not reach.
   // Returns the queue insertions: { afterScans, total }.
   function reconstructByDilation(J, I, width, height) {
      var cap = 1 << 16, Q = new Int32Array(cap), head = 0, count = 0, pushed = 0;
      var push = function (x) {
         if (count === cap) {
            var nQ = new Int32Array(cap * 2);
            for (var t = 0; t < count; t++)
               nQ[t] = Q[(head + t) & (cap - 1)];
            Q = nQ;
            head = 0;
            cap *= 2;
         }
         Q[(head + count) & (cap - 1)] = x;
         count++;
         pushed++;
      };
      var i, j, q, u, v, W1 = width - 1;
      // forward: N+ = (i - 1, j), (i - 1, j - 1), (i, j - 1), (i + 1, j - 1)
      for (j = 0; j < height; j++) {
         q = j * width;
         for (i = 0; i < width; i++, q++) {
            v = J[q];
            if (i > 0 && J[q - 1] > v)
               v = J[q - 1];
            if (j > 0) {
               u = q - width;
               if (J[u] > v)
                  v = J[u];
               if (i > 0 && J[u - 1] > v)
                  v = J[u - 1];
               if (i < W1 && J[u + 1] > v)
                  v = J[u + 1];
            }
            J[q] = v < I[q] ? v : I[q];
         }
      }
      // backward: N- = (i + 1, j), (i - 1, j + 1), (i, j + 1), (i + 1, j + 1); queue p when a
      // neighbour in N- is below J(p) and below its own mask
      for (j = height - 1; j >= 0; j--) {
         q = j * width + W1;
         var down = j < height - 1;
         for (i = W1; i >= 0; i--, q--) {
            v = J[q];
            if (i < W1 && J[q + 1] > v)
               v = J[q + 1];
            if (down) {
               u = q + width;
               if (J[u] > v)
                  v = J[u];
               if (i > 0 && J[u - 1] > v)
                  v = J[u - 1];
               if (i < W1 && J[u + 1] > v)
                  v = J[u + 1];
            }
            if (I[q] < v)
               v = I[q];
            J[q] = v;
            if ((i < W1 && J[q + 1] < v && J[q + 1] < I[q + 1]) ||
                (down && ((J[q + width] < v && J[q + width] < I[q + width]) ||
                          (i > 0 && J[q + width - 1] < v && J[q + width - 1] < I[q + width - 1]) ||
                          (i < W1 && J[q + width + 1] < v && J[q + width + 1] < I[q + width + 1]))))
               push(q);
         }
      }
      var scanned = pushed, last = width * height - width, n, k, ok = [0, 0, 0, 0, 0, 0, 0, 0];
      var offs = [-width - 1, -width, -width + 1, -1, 1, width - 1, width, width + 1];
      // propagation: the 8 neighbours by fixed offsets, a neighbour outside the frame skipped
      while (count > 0) {
         q = Q[head];
         head = (head + 1) & (cap - 1);
         count--;
         v = J[q];
         i = q % width;
         var inner = i > 0 && i < W1 && q >= width && q < last;
         if (!inner) {
            ok[0] = i > 0 && q >= width;
            ok[1] = q >= width;
            ok[2] = i < W1 && q >= width;
            ok[3] = i > 0;
            ok[4] = i < W1;
            ok[5] = i > 0 && q < last;
            ok[6] = q < last;
            ok[7] = i < W1 && q < last;
         }
         for (k = 0; k < 8; k++) {
            if (!inner && !ok[k])
               continue;
            n = q + offs[k];
            var jn = J[n], In = I[n];
            if (jn < v && jn < In) {
               J[n] = v < In ? v : In;
               if (count === cap) {
                  var nQ = new Int32Array(cap * 2);
                  for (var t = 0; t < count; t++)
                     nQ[t] = Q[(head + t) & (cap - 1)];
                  Q = nQ;
                  head = 0;
                  cap *= 2;
               }
               Q[(head + count) & (cap - 1)] = n;
               count++;
               pushed++;
            }
         }
      }
      return { afterScans: scanned, total: pushed };
   }

   // per-pixel combination of two layers of the same length; a new array of a's type
   function maxLayers(a, b) {
      if (!a || typeof a.length !== "number")
         throw new Error("maxLayers: a must be an array of samples");
      checkPixels("maxLayers", "b", b, a.length);
      var out = new a.constructor(a.length);
      for (var q = 0; q < a.length; q++) {
         var u = a[q], v = b[q];
         // u > 0: S > 0 and the object gives the pixel back; a negative v (the inverse
         // layer's smooth level under a dome with S < 0 around) must not undo that:
         // max(u, v). u < 0 implies S < 0 (the starless image is BRIGHTER, e.g. in some
         // galaxy cores), where the inverse layer is S <= u: the lower. u = 0 and v < 0 is
         // either S < 0 or the smooth level under a star: v. u = 0 and v >= 0: v. u NaN
         // stays NaN. With b >= 0 (the diffuse layer) this is u < 0 -> u, else max(u, v).
         if (u > 0)
            out[q] = v > u ? v : u;
         else if (u === u)
            out[q] = (u < 0 || v < 0) ? (v < u ? v : u) : v;
         else
            out[q] = u;
      }
      return out;
   }

   // starless + layer, never below min(starless, 0): a negative layer (the smooth level under a
   // star below 0 where the starless sample is itself near 0) creates no negative sample. Where
   // the layer is 0 the starless sample is copied.
   function composeFromLayer(starless, layer) {
      if (!starless || typeof starless.length !== "number")
         throw new Error("composeFromLayer: starless must be an array of samples");
      var n = starless.length;
      checkPixels("composeFromLayer", "layer", layer, n);
      var out = new Float32Array(n);
      for (var q = 0; q < n; q++) {
         var v = layer[q], a = starless[q];
         if (v === 0)
            out[q] = a;
         else {
            var o = a + v, lo = a < 0 ? a : 0;
            out[q] = o < lo ? lo : o;
         }
      }
      return out;
   }

   // restored = starless + (original - starless) * weights; new array, inputs untouched.
   function composeRestored(original, starless, weights) {
      if (!original || typeof original.length !== "number")
         throw new Error("composeRestored: original must be an array of samples");
      var n = original.length;
      checkPixels("composeRestored", "starless", starless, n);
      checkPixels("composeRestored", "weights", weights, n);
      var out = new Float32Array(n);
      for (var q = 0; q < n; q++) {
         var w = weights[q];
         out[q] = w === 0 ? starless[q] : starless[q] + (original[q] - starless[q]) * w;
      }
      return out;
   }

   return {
      version: "0.14.0",
      DEFAULTS: DEFAULTS,
      RESTORE_DEFAULTS: RESTORE_DEFAULTS,
      NGCIC_TYPES: ["Galaxy", "Galaxy pair", "Galaxy triplet"],
      params: params,
      restoreParams: restoreParams,
      noiseSigma: noiseSigma,
      restoreWeights: restoreWeights,
      composeRestored: composeRestored,
      starRadiusModel: starRadiusModel,
      starCutRadius: starCutRadius,
      restoreLayer: restoreLayer,
      composeFromLayer: composeFromLayer,
      diffuseLayer: diffuseLayer,
      inverseLayer: inverseLayer,
      maxLayers: maxLayers,
      smoothstep: smoothstep,
      offsetSky: offsetSky,
      separationDeg: separationDeg,
      inCone: inCone,
      parseNgcIc: parseNgcIc,
      mergeCatalogs: mergeCatalogs,
      objectGeometry: objectGeometry,
      renderMask: renderMask
   };
})();
