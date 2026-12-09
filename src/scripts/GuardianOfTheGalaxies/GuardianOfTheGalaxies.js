/*
 * Guardian of the Galaxies for PixInsight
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
 * Star removal run without a mask (StarNet2, StarXTerminator...) takes light
 * from galaxies as well: nuclei, small companions, the faint parts of halos.
 * This script gives it back. Workflow: remove the stars WITHOUT a mask, then
 * run this script with the starless result and the original image. The
 * result is a new window <starless id>_galaxies; the two input images are
 * only read.
 *
 * What it does. The removed layer, original minus starless, is examined at
 * the position of every catalog galaxy that falls in the image: PixInsight's
 * NGC-IC catalog, and the PGC and SGA-2020 catalogs that PixInsight queries
 * online from VizieR. Two schemes (SSR_SCHEME):
 *   "inverse" (default): the result is the original minus the stars. The
 *      removed layer is given back everywhere except in the footprints of
 *      the stars, where the smooth level under each star takes its place;
 *      the galaxy restore below runs as well, and the two are combined per
 *      pixel.
 *   "restore": the starless image with the catalog galaxies given back. At
 *      each galaxy the connected blob of removed light is put back, grown out
 *      to where the star removal changed nothing, with a soft edge; where
 *      nothing was removed at a galaxy, nothing changes. With SSR_DIFFUSE the
 *      large smooth pieces of big halos come back too.
 * Stars of the local Gaia database are cut out of what is given back: a star
 * sitting on a galaxy stays removed. The astrometric solution is taken from
 * the starless image when it has one, otherwise from the original. The
 * computations are in starshield-core.js.
 *
 * Inputs. A small dialog asks for the starless image and the original; it
 * proposes the active image as the starless one and the only other open
 * image of the same size as the original. In automation mode (no one to
 * answer a dialog) the proposal is used. Both images must have the same
 * size and channel count; mono and colour images work (for colour the layer
 * is measured on the mean of the channels).
 *
 * Requirements
 *   - PixInsight 1.9.6 or later (JavaScript engine v8).
 *   - starshield-core.js in the same folder as this file.
 *   - An astrometric solution on the starless image or on the original
 *     (solve it first, for example with the ImageSolver script).
 *   - PixInsight's NGC-IC catalog, part of its astrometry scripts.
 *   - Internet access for the PGC and SGA-2020 galaxy catalogs, queried from
 *     the VizieR servers PixInsight knows (the first one that answers). Offline,
 *     or with SSR_ONLINE_CATALOGS false, only the NGC-IC galaxies are known
 *     and the console says so.
 *   - Optional, recommended: a local Gaia database (DR3 or later) set up for
 *     the Gaia process of this PixInsight instance (Process > Gaia). Without
 *     it the stars are not cut out of the restored galaxies and the smooth
 *     step of either scheme is skipped (see SSR_SMOOTH_WITHOUT_GAIA): the
 *     result then has the catalog galaxies only, with a console note.
 *
 * Settings. There is nothing to set in the dialog; the constants under
 * "Parameters" below may be changed, each is explained where it is defined:
 * SSR_SCHEME, SSR_DIFFUSE, SSR_ONLINE_CATALOGS, SSR_USE_GAIA, SSR_STAR_MIN_PM_MAS,
 * SSR_STAR_MIN_PARALLAX_MAS, SSR_DIFFUSE_ALL_MAG, SSR_SMOOTH_WITHOUT_GAIA,
 * SSR_SHOW_WEIGHTS, SSR_RESTORE_OVERRIDES.
 *
 * Use as a library: define SSR_LIBRARY before including this file, then call
 * ssrRestore( starlessWindow, originalWindow[, options] ).
 */

#engine v8
#ifndef SSR_LIBRARY
#feature-id    GuardianOfTheGalaxies : Utilities > Guardian of the Galaxies
#feature-info  Gives back what a star removal without a mask took from the galaxies: by default the \
               original minus the stars (the starless image only in the footprints of Gaia stars, the \
               catalog galaxies restored on top); alternatively the starless image with the catalog \
               galaxies (NGC-IC, and PGC and SGA-2020 from VizieR) put back. Result: a new window \
               &lt;starless id&gt;_galaxies. Needs an astrometric solution on one of the two images.
#script-id     GuardianOfTheGalaxies
#endif

#include <pjsr/UndoFlag.jsh>
#include <pjsr/DataType.jsh>
// the astrometry library names its settings module after this (this script stores no settings)
#ifndef SETTINGS_MODULE
#define SETTINGS_MODULE "GuardianOfTheGalaxies"
#endif
#include <pjsr/astrometry/AstrometricMetadata.js>
// PixInsight's catalog classes: PGCCatalog and SGA2020Catalog, queried from VizieR
#include <pjsr/astrometry/AstronomicalCatalogs.js>
// the computations; guarded, so that another script included in the same run may include it as well
#ifndef STARSHIELD_CORE_INCLUDED
#define STARSHIELD_CORE_INCLUDED
#include "starshield-core.js"
#endif

const SSR_TITLE = "Guardian of the Galaxies";
const SSR_VERSION = "0.7.0";

// ----------------------------------------------------------------------------
// Parameters

// Also show the weight map (0..1, 1 = original restored) as a window <starlessId>_galweights; for inspection only.
const SSR_SHOW_WEIGHTS = false;
// Overrides of the core's restore parameters (see StarshieldCore.RESTORE_DEFAULTS); empty = the core's defaults.
const SSR_RESTORE_OVERRIDES = {};
// Noise sigma of the original: median and MAD of every n-th pixel in both directions (core default 7).
const SSR_SIGMA_STEP = 7;
// Number of restored regions listed in the console, largest first.
const SSR_LIST_LARGEST = 10;
// Cut out the stars of the local Gaia database (stars on a galaxy are not given back); false = no stars.
const SSR_USE_GAIA = true;
// A Gaia source counts as a star when its total proper motion is at least this (mas/yr) ...
const SSR_STAR_MIN_PM_MAS = 5;
// ... or its parallax at least this (mas); other sources (galaxy nuclei among them) are left out.
const SSR_STAR_MIN_PARALLAX_MAS = 1;
// Gaia (E)DR3 catalog epoch 2016.0 as a Julian date: sources move to the observation time with their proper motion.
const SSR_GAIA_EPOCH_JD = 2457389.0;
// Stars are kept within the image plus this margin (px): a star just outside can still reach into a region.
const SSR_STAR_MARGIN_PX = 50;
// Magnitudes at which the console line of the star radius model gives r_cut.
const SSR_MODEL_REPORT_MAGS = [ 8, 10, 12, 14, 16 ];
// Result scheme. "inverse": the original everywhere, the starless image only in the footprints of the stars (default).
// "restore": the starless image with the catalog galaxies (and, with SSR_DIFFUSE, the smooth halos) given back.
const SSR_SCHEME = "inverse";
// "restore" scheme only: also give back the large smooth pieces of galaxy halos (diffuse step); false = objects only.
const SSR_DIFFUSE = true;
// The smooth steps (inverse scheme, diffuse step) mask every Gaia source brighter than this G magnitude, plus the fainter stars of the criterion above.
const SSR_DIFFUSE_ALL_MAG = 14;
// Without a Gaia database the smooth steps are skipped (objects only); true runs them without star masks (bright stars' wings can come back).
const SSR_SMOOTH_WITHOUT_GAIA = false;
// Query the PGC and SGA-2020 galaxy catalogs online (VizieR, the first of PixInsight's mirrors that answers);
// false = no network, only the NGC-IC galaxies are known.
const SSR_ONLINE_CATALOGS = true;
// A PGC answer without a single record for a cone at least this large (deg) is taken as no answer, and the next server is asked.
const SSR_PGC_EMPTY_MIN_DEG = 0.5;
// A console warning when star footprints cover more than this fraction of the frame.
const SSR_FOOTPRINT_WARN_FRACTION = 0.5;
// PixInsight's NGC-IC catalog, next to its astrometry scripts (HyperLEDA axes and position angles).
const SSR_NGCIC_PATH = CoreApplication.includeDirPath + "/pjsr/astrometry/NGC-IC.csv";
// The catalogs and the Gaia query are cut to a cone: field centre, centre-to-corner distance plus this margin (deg).
// It must cover SSR_STAR_MARGIN_PX at the image scale.
const SSR_CONE_MARGIN_DEG = 0.1;

// ----------------------------------------------------------------------------
// Catalogs

function ssrNormRa( ra )
{
   ra %= 360;
   return (ra < 0) ? ra + 360 : ra;
}

/*
 * A valid view identifier made from base, not used by any view: invalid
 * characters become '_', and a number is appended when base is taken.
 */
function ssrUniqueViewId( base )
{
   let id = String( base ).replace( /[^A-Za-z0-9_]/g, "_" );
   if ( !/^[A-Za-z_]/.test( id ) )
      id = "_" + id;
   let candidate = id;
   for ( let n = 1; ; ++n )
   {
      let view = View.viewById( candidate );
      if ( view === null || view.isNull )
         return candidate;
      candidate = id + n;
   }
}

/*
 * Copies the astrometric solution of sourceWindow to targetWindow (PixInsight
 * copies it when the pixel sizes match), so that the new image can be
 * annotated. Returns whether the target has a solution afterwards.
 */
function ssrCopySolution( targetWindow, sourceWindow )
{
   try
   {
      targetWindow.copyAstrometricSolution( sourceWindow );
      return targetWindow.hasAstrometricSolution;
   }
   catch ( error )
   {
      console.warningln( "** " + SSR_TITLE + ": the astrometric solution was not copied to "
                         + targetWindow.mainView.id + ": " + error.message );
      return false;
   }
}

/*
 * A record of PixInsight's catalog classes (CatalogRecord) as a plain record
 * for StarshieldCore.mergeCatalogs:
 *   { ra, dec   deg: the position the catalog class computed for the
 *               observation time of the image
 *     maj       arcmin; 0 when the catalog gives no size
 *     min       arcmin, maj / axis ratio (maj without an axis ratio)
 *     pa        deg east of north, or null
 *     mag       or null
 *     name      as the catalog gives it ("PGC<n>" for PGC)
 *     pgc       the PGC number, or null
 *     source    "pgc" | "sga" }
 */
function ssrPlainRecord( record, source )
{
   let num = v => (typeof v == "number" && isFinite( v )) ? v : null;
   let maj = (num( record.diameter ) !== null && record.diameter > 0) ? record.diameter * 60 : 0;
   let ratio = (num( record.axisRatio ) !== null && record.axisRatio > 1) ? record.axisRatio : 1;
   let name = String( record.name ?? "" ).trim();
   let pgcMatch = /^PGC\s*(\d+)$/i.exec( (source == "pgc") ? name : String( record["PGC"] ?? "" ).trim() );
   return { ra: record.posRD.x, dec: record.posRD.y, maj: maj, min: maj / ratio, pa: num( record.posAngle ),
            mag: num( record.magnitude ), name: name, pgc: pgcMatch ? parseInt( pgcMatch[1], 10 ) : null, source: source };
}

/*
 * The online galaxy catalogs: PGC, then SGA-2020, through PixInsight's catalog
 * classes. PGC is asked from the VizieR mirrors of VizierCatalog.mirrors in
 * order until one answers. SGA-2020 starts with the mirror that answered for
 * PGC and goes on with the others if that one fails; when no mirror answered
 * for PGC, SGA-2020 is not asked at all (a dead network costs one round of
 * attempts, not two). A PGC answer without a single record for a cone of
 * SSR_PGC_EMPTY_MIN_DEG or more is not credible (PGC covers the whole sky
 * densely; servers have been seen to answer so): it counts as no answer from
 * that server and the next one is asked. An empty SGA-2020 answer is accepted
 * (that catalog does not cover the whole sky). The records are converted
 * (ssrPlainRecord) and cut to the cone. One console line per catalog that
 * answered; it says how many servers failed before it (PixInsight writes its
 * own error line for each).
 * A query already made in the same script run (a library caller calling
 * twice) comes from PixInsight's query cache, which lives as long as the
 * script run.
 *
 * @return { pgc, sga   [] of plain records, or null when no mirror answered
 *           status     { pgc, sga: { mirror (address, "cache", or null), ms (all
 *                      attempts), tried (mirrors asked), received (records
 *                      before the cone cut), records, error (last error),
 *                      empty (answers without records rejected), skipped
 *                      (SGA-2020 not asked) } }
 *           attempts   mirrors asked in all }
 */
function ssrQueryOnlineCatalogs( metadata, cone )
{
   let order = VizierCatalog.mirrors.map( m => m.address );
   let result = { pgc: null, sga: null, status: {}, attempts: 0 };
   for ( let [ key, label, make ] of [ [ "pgc", "PGC", () => new PGCCatalog ], [ "sga", "SGA-2020", () => new SGA2020Catalog ] ] )
   {
      let st = { mirror: null, ms: 0, tried: 0, received: 0, records: 0, error: "", empty: 0, skipped: false };
      if ( key == "sga" && result.pgc === null )
      {
         st.skipped = true;
         st.error = "not asked: no server answered for PGC";
         result.status[key] = st;
         continue;
      }
      let t0 = Date.now();
      for ( let address of order )
      {
         let catalog = make();
         ++st.tried;
         try
         {
            catalog.Load( metadata, address );
         }
         catch ( error )
         {
            catalog.objects = null;
            catalog.lastError = error.message;
         }
         if ( catalog.objects && key == "pgc" && catalog.objects.length == 0 && cone.radius >= SSR_PGC_EMPTY_MIN_DEG )
         {
            // an empty PGC answer for a large cone: not credible, ask the next server (an empty answer is never cached)
            ++st.empty;
            st.error = "the answer had no records (a cone of " + cone.radius.toFixed( 2 ) + " deg)";
            continue;
         }
         if ( catalog.objects )
         {
            // a query answered from PixInsight's cache does not download: it leaves no bounds
            st.mirror = (catalog.bounds === undefined) ? "cache" : address;
            let records = [];
            for ( let o of catalog.objects )
               if ( o && o.posRD )
               {
                  ++st.received;
                  let r = ssrPlainRecord( o, key );
                  if ( StarshieldCore.inCone( r.ra, r.dec, cone ) )
                     records.push( r );
               }
            result[key] = records;
            st.records = records.length;
            break;
         }
         // the library's message ends with the whole query URL: keep the reason only
         st.error = String( catalog.lastError || "no answer" ).replace( /:?\s*https?:\/\/\S+.*$/, "" ).trim() || "no answer";
      }
      st.ms = Date.now() - t0;
      result.status[key] = st;
      result.attempts += st.tried;
      if ( result[key] !== null )
      {
         let servers = n => n + (n == 1 ? " server" : " servers"), failed = st.tried - 1 - st.empty, before = [];
         if ( failed > 0 )
            before.push( servers( failed ) + " did not answer" );
         if ( st.empty > 0 )
            before.push( servers( st.empty ) + " answered without a single record" );
         console.writeln( "<end><cbr>" + label + ": " + st.records + " galaxies from "
                          + (st.mirror == "cache" ? "the query cache of this script run" : st.mirror) + " in " + (st.ms / 1000).toFixed( 1 ) + " s"
                          + (before.length ? " (" + before.join( " and " ) + " before it)" : "")
                          + (key == "sga" && st.received == 0 ? " (an empty answer: SGA-2020 does not cover the whole sky)" : "") );
         // the second catalog starts with the mirror that answered
         if ( st.mirror != "cache" )
            order = [ st.mirror ].concat( order.filter( a => a != st.mirror ) );
      }
   }
   return result;
}

/*
 * The catalog galaxies around a plate-solved image window: NGC-IC, cut to the
 * cone of the field, and the PGC and SGA-2020 records, merged by
 * StarshieldCore.mergeCatalogs with its default merge parameters (same PGC
 * number, or nearly the same position). No size cut. The window is only read.
 *
 * catalogRecords  optional { pgc: [...], sga: [...] } of plain records (as
 *                 ssrPlainRecord makes them): used instead of the online
 *                 query, which then does not run
 * onlineCatalogs  optional true / false: query PGC and SGA-2020 online
 *                 (default SSR_ONLINE_CATALOGS)
 *
 * PGC and SGA-2020 come from ssrQueryOnlineCatalogs() when online catalogs are
 * on; a catalog that no mirror delivers is missing, with one warning line for
 * all missing catalogs, and the run continues.
 *
 * @return null when the window has no usable astrometric solution (a message
 *         is written to the console); otherwise
 *         { objects      merged catalog objects in the cone (sorted by ra, dec, name)
 *           toPixel      (ra, dec) -> {x, y} | null, image coordinates of the solution
 *           metadata     the AstrometricMetadata of the window
 *           cone         { ra, dec, radius } in deg
 *           extra        { pgc, sga }: the plain records given to the merge (null: missing)
 *           online       { source "caller" | "vizier" | "off", status (of the query, or null),
 *                        attempts (mirrors asked in all; 0 without a query) }
 *           stats        { ngcic (null when not read), merge } statistics of the core
 *           notes        the console notes and warnings written about the catalogs
 *           timings      { metadata, ngcicRead, ngcicParse, online, merge } in ms
 *           referenceSystem, files { ngcic } (null when not read), viewId, width, height,
 *           scaleArcsec  image scale, arcsec/px }
 * Throws when no catalog at all was available or NGC-IC cannot be read.
 */
function ssrLoadCatalogs( window, catalogRecords, onlineCatalogs )
{
   let online = { source: "off", status: null, attempts: 0 };
   let useOnline = (onlineCatalogs !== undefined && onlineCatalogs !== null) ? !!onlineCatalogs : SSR_ONLINE_CATALOGS;
   let timings = {}, notes = [];
   let lap = ( name, t ) => { timings[name] = Date.now() - t; return Date.now(); };

   if ( window === null || window === undefined || window.isNull )
   {
      console.criticalln( "*** " + SSR_TITLE + ": there is no image." );
      return null;
   }
   let view = window.mainView;
   if ( !window.hasAstrometricSolution )
   {
      console.criticalln( "*** " + SSR_TITLE + ": " + view.id + " has no astrometric solution. Solve it first "
                          + "(for example with the ImageSolver script)." );
      return null;
   }

   let t = Date.now();
   let metadata = new AstrometricMetadata;
   metadata.ExtractMetadata( window );
   if ( !metadata.projection || !metadata.ref_I_G || !metadata.ref_G_I )
   {
      console.criticalln( "*** " + SSR_TITLE + ": the astrometric solution of " + view.id + " could not be read." );
      return null;
   }
   t = lap( "metadata", t );

   let referenceSystem = String( metadata.referenceSystem );
   if ( referenceSystem.toUpperCase() != "ICRS" )
      console.warningln( "** " + SSR_TITLE + ": the astrometric solution of " + view.id + " refers to " + referenceSystem
                         + ", the catalog positions to ICRS: positions may be shifted (up to ~20\" for GCRS or apparent places)." );

   let cone = { ra: ssrNormRa( metadata.ra ), dec: metadata.dec, radius: metadata.SearchRadius() + SSR_CONE_MARGIN_DEG };

   // NGC-IC, then PGC and SGA-2020; no catalog at all is an error.
   let haveNgcIc = File.exists( SSR_NGCIC_PATH );
   let ngcic = null;
   if ( haveNgcIc )
   {
      let text = File.readTextFile( SSR_NGCIC_PATH );
      t = lap( "ngcicRead", t );
      ngcic = StarshieldCore.parseNgcIc( text, { cone: cone } );
      t = lap( "ngcicParse", t );
   }
   else
      console.warningln( "** " + SSR_TITLE + ": NGC-IC catalog not found, skipped: " + SSR_NGCIC_PATH );

   t = Date.now();
   let extra = { pgc: null, sga: null };
   if ( catalogRecords !== undefined && catalogRecords !== null )
   {
      online.source = "caller";
      extra.pgc = Array.from( catalogRecords.pgc ?? [] );
      extra.sga = Array.from( catalogRecords.sga ?? [] );
      console.writeln( "<end><cbr>PGC: " + extra.pgc.length + " galaxies given by the caller (no query)" );
      console.writeln( "SGA-2020: " + extra.sga.length + " galaxies given by the caller (no query)" );
   }
   else if ( useOnline )
   {
      online.source = "vizier";
      let q = ssrQueryOnlineCatalogs( metadata, cone );
      extra.pgc = q.pgc;
      extra.sga = q.sga;
      online.status = q.status;
      online.attempts = q.attempts;
      let line = null;
      let p = q.status.pgc;
      if ( q.pgc === null && p.empty > 0 )
         line = "the PGC catalog came back empty (" + p.empty + " of " + p.tried + " servers answered without a single record for a cone of "
                + cone.radius.toFixed( 2 ) + " deg, " + (p.tried - p.empty) + " did not answer; " + (p.ms / 1000).toFixed( 1 ) + " s), so SGA-2020 was"
                + " not asked: only the NGC-IC galaxies are known";
      else if ( q.pgc === null )
         line = "no VizieR server answered for PGC (" + p.tried + " tried in " + (p.ms / 1000).toFixed( 1 ) + " s; "
                + p.error + "), so SGA-2020 was not asked: only the NGC-IC galaxies are known";
      else if ( q.sga === null )
         line = "no VizieR server answered for SGA-2020 (" + q.status.sga.tried + " tried in " + (q.status.sga.ms / 1000).toFixed( 1 ) + " s; "
                + q.status.sga.error + "): the galaxies of SGA-2020 are missing";
      if ( line !== null )
      {
         line = "** " + SSR_TITLE + ": " + line + "; the run continues.";
         console.warningln( "<end><cbr>" + line );
         notes.push( line );
      }
   }
   else
   {
      let line = SSR_TITLE + ": online catalogs switched off (SSR_ONLINE_CATALOGS): only the NGC-IC galaxies are known.";
      console.noteln( "<end><cbr>" + line );
      notes.push( line );
   }
   t = lap( "online", t );
   let extraList = (extra.pgc ?? []).concat( extra.sga ?? [] );
   if ( !haveNgcIc && extraList.length == 0 )
      throw new Error( "no galaxy catalog is available: " + SSR_NGCIC_PATH + " is missing and PGC / SGA-2020 gave nothing" );

   let merged = StarshieldCore.mergeCatalogs( ngcic ? ngcic.objects : [], extraList, {} );
   t = lap( "merge", t );

   // Image coordinates of the solution: x right, y down, pixel centres at +0.5; null when unprojectable.
   let toPixel = ( ra, dec ) =>
   {
      let p = metadata.Convert_RD_I( new Point( ssrNormRa( ra ), dec ), true/*unscaled*/ );
      return (p && isFinite( p.x ) && isFinite( p.y )) ? { x: p.x, y: p.y } : null;
   };

   return {
      objects: merged.objects,
      toPixel: toPixel,
      metadata: metadata,
      cone: cone,
      extra: extra,
      online: online,
      stats: { ngcic: ngcic ? ngcic.stats : null, merge: merged.stats },
      notes: notes,
      timings: timings,
      referenceSystem: referenceSystem,
      files: { ngcic: haveNgcIc ? SSR_NGCIC_PATH : null },
      viewId: view.id,
      width: view.image.width,
      height: view.image.height,
      scaleArcsec: metadata.resolution * 3600
   };
}

/*
 * Console lines about the image and the catalogs, for a result of ssrLoadCatalogs().
 */
function ssrPrintCatalogSummary( catalogs )
{
   let s = catalogs.stats, cone = catalogs.cone, ms = s.merge;
   console.writeln( "<end><cbr>" + catalogs.viewId + ": " + catalogs.width + "x" + catalogs.height + ", "
                    + catalogs.scaleArcsec.toFixed( 3 ) + "\"/px, solution " + catalogs.referenceSystem );
   console.writeln( "Cone: RA " + cone.ra.toFixed( 5 ) + ", Dec " + (cone.dec >= 0 ? "+" : "") + cone.dec.toFixed( 5 )
                    + ", radius " + cone.radius.toFixed( 4 ) + " deg" );
   if ( s.ngcic )
      console.writeln( "NGC-IC: " + s.ngcic.passed + " galaxy rows in the cone, " + s.ngcic.objects
                       + " objects after merging rows of the same PGC" );
   let e = catalogs.extra, src = ms.sources ?? {};
   let n = ( list, k ) => (list === null) ? "missing" : (src[k] ? src[k].kept + " of " + list.length : String( list.length ));
   console.writeln( "Merged: " + ms.total + " objects: NGC-IC " + (s.ngcic ? s.ngcic.objects : "missing") + ", PGC " + n( e.pgc, "pgc" )
                    + ", SGA-2020 " + n( e.sga, "sga" ) + " (a galaxy already in an earlier catalog counts once)" );
}

// ----------------------------------------------------------------------------

/*
 * Default images for the dialog and for automation mode: the active image as
 * the starless one; as the original, the only other open image of the same
 * size and channel count, not counting result windows of this script
 * (<id>_galaxies, <id>_galweights) and galaxy masks (<id>_galmask).
 */
function ssrDefaultWindows()
{
   let active = ImageWindow.activeWindow;
   let starless = (active && !active.isNull) ? active : null;
   let original = null, candidates = [];
   if ( starless !== null )
   {
      let img = starless.mainView.image;
      candidates = Array.from( ImageWindow.windows ).filter( w =>
         !w.isNull && w.mainView.id != starless.mainView.id
         && !/_(galaxies|galweights|galmask)\d*$/.test( w.mainView.id )
         && w.mainView.image.width == img.width && w.mainView.image.height == img.height
         && w.mainView.image.numberOfChannels == img.numberOfChannels );
      if ( candidates.length == 1 )
         original = candidates[0];
   }
   return { starless: starless, original: original, candidates: candidates.map( w => w.mainView.id ) };
}

/*
 * The samples of every channel of an image, as Float32Array.
 */
function ssrChannels( image )
{
   let rect = new Rect( 0, 0, image.width, image.height ), out = [];
   for ( let c = 0; c < image.numberOfChannels; ++c )
      out.push( image.toFloat32Array( rect, c ) );
   return out;
}

/*
 * The mean of the channels (the channel itself for a mono image).
 */
function ssrChannelMean( channels )
{
   if ( channels.length == 1 )
      return channels[0];
   let n = channels[0].length, k = channels.length, mean = new Float32Array( n );
   for ( let q = 0; q < n; ++q )
   {
      let s = 0;
      for ( let c = 0; c < k; ++c )
         s += channels[c][q];
      mean[q] = s / k;
   }
   return mean;
}

/*
 * The element type of a layer array, as measured at run time: { type, bytes }
 * (bytes per pixel), or null without an array.
 */
function ssrArrayKind( a )
{
   if ( !a )
      return null;
   let type = (a instanceof Float32Array) ? "Float32" : ((a instanceof Float64Array) ? "Float64"
              : Object.prototype.toString.call( a ).slice( 8, -1 ));
   return { type: type, bytes: a.BYTES_PER_ELEMENT ?? null };
}

// Whether the star radius model could not be measured and a fallback is used (the core's flag, or no valid magnitude bin).
function ssrModelFallback( model )
{
   return model !== null && model !== undefined
          && (model.fallback === true || (model.stats && model.stats.fallback === true) || model.valid === false);
}

// The non-empty strings of a possibly nested array (Gaia reports databaseFilePaths as an array of arrays).
function ssrFlatten( v )
{
   if ( v === null || v === undefined )
      return [];
   if ( typeof v == "string" )
      return (v.trim().length > 0) ? [ v ] : [];
   if ( typeof v.length == "number" )
   {
      let out = [];
      for ( let i = 0; i < v.length; ++i )
         out = out.concat( ssrFlatten( v[i] ) );
      return out;
   }
   return [];
}

/*
 * The local Gaia database of this PixInsight instance, as the Gaia process
 * reports it (get-info): the best available data release first, then DR3.
 *
 * @return { available, dataRelease, magLow, magHigh, files, message }
 */
function ssrGaiaInfo()
{
   if ( typeof Gaia == "undefined" )
      return { available: false, message: "the Gaia process is not installed" };
   let releases = [ Gaia.DataRelease_BestAvailable, Gaia.DataRelease_3 ].filter( r => r !== undefined );
   let tried = [];
   for ( let release of releases )
   {
      let info = new Gaia;
      info.command = "get-info";
      info.dataRelease = release;
      info.verbosity = 0;
      let ok = false;
      try
      {
         ok = info.executeGlobal();
      }
      catch ( error )
      {
         tried.push( "release " + release + ": " + error.message );
         continue;
      }
      let files = ssrFlatten( info.databaseFilePaths );
      if ( ok && info.isValid && files.length > 0 )
         return { available: true, dataRelease: release, magLow: info.databaseMagnitudeLow, magHigh: info.databaseMagnitudeHigh,
                  files: files, message: "" };
      tried.push( "release " + release + ": executed " + ok + ", valid " + info.isValid + ", " + files.length + " database file(s)" );
   }
   return { available: false, message: "no valid database (" + tried.join( "; " ) + ")" };
}

/*
 * The stars of the local Gaia database around the image: the cone of the
 * catalogs, sources moved to the observation time with their proper motion,
 * within the image plus SSR_STAR_MARGIN_PX. Two lists:
 *   stars          sources with hypot(pmra, pmdec) >= SSR_STAR_MIN_PM_MAS or
 *                  parallax >= SSR_STAR_MIN_PARALLAX_MAS (the object restore)
 *   diffuseStars   those, plus every source brighter than SSR_DIFFUSE_ALL_MAG
 *                  (the diffuse step must mask every bright star)
 *
 * @return { stars, diffuseStars [{ x, y, mag, ra, dec, pmra, pmdec, parx }],
 *           both null when no database is available, info (ssrGaiaInfo),
 *           sources (in the cone), notStars, brightAdded (diffuse-only
 *           sources), outside, epochYears, observationTime }
 */
function ssrGaiaStars( catalogs, width, height )
{
   let info = ssrGaiaInfo();
   let result = { stars: null, diffuseStars: null, info: info, sources: 0, notStars: 0, brightAdded: 0, outside: 0,
                  epochYears: 0, observationTime: null };
   if ( !info.available )
      return result;
   let server = new Gaia;
   server.command = "search";
   server.dataRelease = info.dataRelease;
   server.centerRA = catalogs.cone.ra;
   server.centerDec = catalogs.cone.dec;
   server.radius = catalogs.cone.radius;
   server.magnitudeLow = -1.5;
   server.magnitudeHigh = info.magHigh;
   server.sourceLimit = 20000000;
   server.exclusionFlags = 0;
   server.inclusionFlags = 0;
   server.generateTextOutput = false;
   server.verbosity = 0;
   if ( !server.executeGlobal() )
   {
      info.available = false;
      info.message = "the Gaia search failed";
      return result;
   }
   let jd = catalogs.metadata.observationTime;
   result.observationTime = jd ? jd : null;
   result.epochYears = jd ? (jd - SSR_GAIA_EPOCH_JD) / 365.25 : 0;
   let S = server.sources, M = SSR_STAR_MARGIN_PX, stars = [], diffuseStars = [];
   result.sources = S.length;
   for ( let i = 0; i < S.length; ++i )
   {
      let s = S[i];
      let ra = s[Gaia.sources_ra], dec = s[Gaia.sources_dec], mag = s[Gaia.sources_magG];
      let pmra = s[Gaia.sources_pmra], pmdec = s[Gaia.sources_pmdec], parx = s[Gaia.sources_parx];
      let isStar = Math.hypot( pmra, pmdec ) >= SSR_STAR_MIN_PM_MAS || parx >= SSR_STAR_MIN_PARALLAX_MAS;
      let bright = mag < SSR_DIFFUSE_ALL_MAG;
      if ( !isStar && !bright )
      {
         ++result.notStars;
         continue;
      }
      if ( isFinite( pmra ) && isFinite( pmdec ) )
      {
         // pmra is mu_alpha * cos(dec), mas/yr
         ra += pmra / 3600000 / Math.cos( dec * Math.PI / 180 ) * result.epochYears;
         dec += pmdec / 3600000 * result.epochYears;
      }
      let p = catalogs.toPixel( ra, dec );
      if ( p === null || p.x < -M || p.y < -M || p.x >= width + M || p.y >= height + M )
      {
         ++result.outside;
         continue;
      }
      let star = { x: p.x, y: p.y, mag: mag, ra: ra, dec: dec, pmra: pmra, pmdec: pmdec, parx: parx };
      diffuseStars.push( star );
      if ( isStar )
         stars.push( star );
      else
         ++result.brightAdded;
   }
   result.stars = stars;
   result.diffuseStars = diffuseStars;
   return result;
}

function ssrIdentical( a, b )
{
   for ( let c = 0; c < a.length; ++c )
   {
      let x = a[c], y = b[c];
      for ( let q = 0, n = x.length; q < n; ++q )
         if ( x[q] !== y[q] )
            return false;
   }
   return true;
}

/*
 * Restores the catalog galaxies of starlessWindow from originalWindow. Both
 * windows are only read.
 *
 * options (optional), for tests and for callers with their own star lists:
 *   stars         the stars to cut out of the object restore, [{ x, y, mag }]
 *                 in image coordinates of these images (G magnitude); given,
 *                 it replaces the Gaia query (an empty list = no stars)
 *   diffuseStars  the stars the smooth step (inverse or diffuse) masks, same
 *                 form; given, it replaces the Gaia list (an empty list = no
 *                 star masks)
 *   scheme        "inverse" | "restore" (default SSR_SCHEME)
 *   diffuse       true / false, "restore" scheme only: run the diffuse step
 *                 or not (default SSR_DIFFUSE); false = objects only
 *   catalogRecords  { pgc: [...], sga: [...] } of plain records (see
 *                 ssrPlainRecord); given, they replace the online query (no
 *                 network), as stars replaces the Gaia query
 *   onlineCatalogs  true / false: query PGC and SGA-2020 online (default
 *                 SSR_ONLINE_CATALOGS); false = NGC-IC only, no network
 * The star radius model is measured on the object list when it has stars,
 * otherwise on the smooth list.
 *
 * @return null when the inputs are refused (a message is written to the
 *         console: same image twice, different geometry, no astrometric
 *         solution, identical images); otherwise
 *         { resultWindow   new hidden window <starlessId>_galaxies, the composed image
 *           weightsWindow  the weight map window when SSR_SHOW_WEIGHTS, otherwise null
 *           weights        Float32Array of the weight map when SSR_SHOW_WEIGHTS, otherwise null
 *           layer          what was added to the starless image: the object layer, or
 *                          with a smooth step StarshieldCore.maxLayers of the object layer
 *                          and the inverse / diffuse layer (channel mean for colour images)
 *           layerTypes     { object, smooth (or null), total }: the array type of each
 *                          layer as measured, { type "Float32" | "Float64", bytes per pixel }
 *           scheme         "inverse" | "restore"
 *           inverse        { ran, note, list (the stars masked, or null), stats (of
 *                          StarshieldCore.inverseLayer, or null), originalPx (inverse layer
 *                          equal to original - starless rounded to the layer's type),
 *                          smoothPx (the rest), ms }
 *           diffuse        { ran, note, list (the stars masked, or null), stats (of
 *                          StarshieldCore.diffuseLayer, or null), above03Px (diffuse layer
 *                          > 0.3 sigma), ms }
 *           footprints     { step "inverse" | "diffuse", fraction (of the frame in star
 *                          footprints: inverse w > 0, diffuse the listed stars' discs),
 *                          discFraction (inside listed stars' discs) }, or null without
 *                          a smooth step
 *           rows           one row per catalog object in the image (StarshieldCore.restoreLayer)
 *           stats          statistics of restoreLayer
 *           sigma          noiseSigma() of the original (channel mean)
 *           objects        the objects given to the core: { name, pgc, source, ra, dec, maj, min, pa, mag, x, y }
 *           stars          { source "caller" | "gaia" | "none", list (the stars given to the object
 *                          restore, or null), note, gaia (the ssrGaiaStars result, or null) }
 *           starModel      the star radius model (StarshieldCore.starRadiusModel), or null without stars
 *           catalogs       the result of ssrLoadCatalogs() for the solved image
 *           solvedFrom     id of the image whose astrometric solution was used
 *           solutionCopied, params, timings { name: ms } }
 * Throws when neither catalog file exists or a catalog cannot be read.
 */
function ssrRestore( starlessWindow, originalWindow, options )
{
   let t0 = Date.now();
   let timings = {};
   options = options ?? {};
   for ( let key in options )
      if ( key != "stars" && key != "diffuseStars" && key != "diffuse" && key != "scheme" && key != "catalogRecords" && key != "onlineCatalogs" )
         throw new Error( "ssrRestore: unknown option '" + key + "'" );
   if ( options.onlineCatalogs !== undefined && typeof options.onlineCatalogs != "boolean" )
      throw new Error( "ssrRestore: onlineCatalogs must be true or false" );
   if ( options.catalogRecords !== undefined && options.catalogRecords !== null )
      for ( let k of [ "pgc", "sga" ] )
         if ( options.catalogRecords[k] !== undefined && !Array.isArray( options.catalogRecords[k] ) )
            throw new Error( "ssrRestore: catalogRecords." + k + " must be an array" );
   let scheme = (options.scheme !== undefined) ? options.scheme : SSR_SCHEME;
   if ( scheme != "inverse" && scheme != "restore" )
      throw new Error( "ssrRestore: unknown scheme '" + scheme + "' (\"inverse\" or \"restore\")" );
   let runDiffuse = scheme == "restore" && ((options.diffuse !== undefined) ? !!options.diffuse : SSR_DIFFUSE);
   let needSmooth = scheme == "inverse" || runDiffuse;
   let refuse = message =>
   {
      console.criticalln( "*** " + SSR_TITLE + ": " + message + " Nothing was created." );
      return null;
   };

   if ( !starlessWindow || starlessWindow.isNull || !originalWindow || originalWindow.isNull )
      return refuse( "two images are needed: the starless result and the original with stars." );
   let sv = starlessWindow.mainView, ov = originalWindow.mainView;
   if ( sv.id == ov.id )
      return refuse( "the same image, " + sv.id + ", was chosen as the starless one and as the original." );
   let simg = sv.image, oimg = ov.image;
   let W = simg.width, H = simg.height, nc = simg.numberOfChannels;
   if ( oimg.width != W || oimg.height != H || oimg.numberOfChannels != nc )
      return refuse( "the images differ: " + sv.id + " is " + W + "x" + H + "x" + nc + ", " + ov.id + " is "
                     + oimg.width + "x" + oimg.height + "x" + oimg.numberOfChannels + "." );
   let solved = starlessWindow.hasAstrometricSolution ? starlessWindow : (originalWindow.hasAstrometricSolution ? originalWindow : null);
   if ( solved === null )
      return refuse( "neither " + sv.id + " nor " + ov.id + " has an astrometric solution. Solve one of them first "
                     + "(for example with the ImageSolver script)." );

   // Pixels: every channel; the weights come from the mean of the channels.
   let t = Date.now();
   let orig = ssrChannels( oimg ), star = ssrChannels( simg );
   timings.readSamples = Date.now() - t;
   if ( ssrIdentical( orig, star ) )
      return refuse( sv.id + " and " + ov.id + " are identical: nothing was removed." );
   t = Date.now();
   let O = ssrChannelMean( orig ), S = ssrChannelMean( star );
   timings.channelMean = Date.now() - t;

   t = Date.now();
   let noise = StarshieldCore.noiseSigma( O, W, H, SSR_SIGMA_STEP );
   timings.sigma = Date.now() - t;
   if ( !(noise.sigma > 0) || !isFinite( noise.sigma ) )
      return refuse( "the noise of " + ov.id + " cannot be measured (sigma " + noise.sigma + ")." );

   t = Date.now();
   let catalogs = ssrLoadCatalogs( solved, options.catalogRecords, options.onlineCatalogs );
   if ( catalogs === null )
      return null;
   timings.catalogs = Date.now() - t;

   // Every catalog object that projects into the image, whatever its size.
   t = Date.now();
   let objects = [];
   for ( let o of catalogs.objects )
   {
      let p = catalogs.toPixel( o.ra, o.dec );
      if ( p !== null && p.x >= 0 && p.y >= 0 && p.x < W && p.y < H )
         objects.push( { name: o.name, pgc: o.pgc, source: o.source, ra: o.ra, dec: o.dec, maj: o.maj, min: o.min,
                         pa: o.pa, mag: o.mag, x: p.x, y: p.y } );
   }
   timings.project = Date.now() - t;

   // Stars: the caller's lists, or the local Gaia database, or none.
   t = Date.now();
   let stars = { source: "none", list: null, note: "", gaia: null };
   let callerStars = options.stars !== undefined && options.stars !== null;
   let callerDiffuse = options.diffuseStars !== undefined && options.diffuseStars !== null;
   if ( SSR_USE_GAIA && (!callerStars || (needSmooth && !callerDiffuse)) )
      stars.gaia = ssrGaiaStars( catalogs, W, H );
   let gaiaOk = stars.gaia !== null && stars.gaia.stars !== null;
   if ( callerStars )
   {
      stars.source = "caller";
      stars.list = Array.from( options.stars );
      stars.note = stars.list.length + " stars given by the caller";
   }
   else if ( !SSR_USE_GAIA )
      stars.note = "Gaia switched off (SSR_USE_GAIA): stars are not cut out";
   else if ( !gaiaOk )
      stars.note = "no local Gaia database: stars are not cut out (" + stars.gaia.info.message + ")";
   else
   {
      stars.source = "gaia";
      stars.list = stars.gaia.stars;
      stars.note = "Gaia: " + stars.gaia.sources + " sources in the cone, " + stars.list.length + " stars (proper motion >= "
                   + SSR_STAR_MIN_PM_MAS + " mas/yr or parallax >= " + SSR_STAR_MIN_PARALLAX_MAS + " mas) within the image + "
                   + SSR_STAR_MARGIN_PX + " px"
                   + (stars.gaia.observationTime ? ", moved " + stars.gaia.epochYears.toFixed( 2 ) + " yr to the observation time"
                                                 : "; the image has no observation time: catalog positions (epoch 2016.0) used");
   }
   // The star list of the smooth step (inverse or diffuse): every bright star must be masked.
   let smoothList = null, smoothWhy = "";
   if ( callerDiffuse )
      smoothList = Array.from( options.diffuseStars );
   else if ( gaiaOk )
      smoothList = stars.gaia.diffuseStars;
   else if ( SSR_SMOOTH_WITHOUT_GAIA )
      smoothList = [];
   else
      smoothWhy = (SSR_USE_GAIA ? "no local Gaia database" : "Gaia switched off")
                  + ", and without star masks the wings of bright stars would come back (SSR_SMOOTH_WITHOUT_GAIA)";
   let diffuse = { ran: false, note: "", list: null, stats: null, above03Px: 0, ms: 0 };
   let inverse = { ran: false, note: "", list: null, stats: null, originalPx: 0, smoothPx: 0, ms: 0 };
   if ( scheme == "restore" )
   {
      inverse.note = "not used (scheme restore)";
      if ( !runDiffuse )
         diffuse.note = "switched off";
      else if ( smoothList === null )
         diffuse.note = "skipped: " + smoothWhy;
      else
         diffuse.list = smoothList;
   }
   else
   {
      diffuse.note = "not used (scheme inverse)";
      if ( smoothList === null )
         inverse.note = "skipped, the result has the catalog objects only: " + smoothWhy;
      else
         inverse.list = smoothList;
   }
   timings.stars = Date.now() - t;

   t = Date.now();
   let params = StarshieldCore.restoreParams( SSR_RESTORE_OVERRIDES );
   let starModel = null;
   let modelStars = (stars.list !== null && stars.list.length > 0) ? stars.list
                    : ((smoothList !== null && smoothList.length > 0) ? smoothList : null);
   let layerOptions = { overrides: SSR_RESTORE_OVERRIDES, returnWeights: SSR_SHOW_WEIGHTS };
   if ( modelStars !== null )
      starModel = StarshieldCore.starRadiusModel( O, S, W, H, modelStars, noise.sigma,
                                                  { objects: objects, scaleArcsec: catalogs.scaleArcsec, overrides: SSR_RESTORE_OVERRIDES } );
   if ( stars.list !== null && stars.list.length > 0 )
   {
      layerOptions.stars = stars.list;
      layerOptions.starModel = starModel;
   }
   timings.starModel = Date.now() - t;
   t = Date.now();
   let r = StarshieldCore.restoreLayer( O, S, W, H, objects, catalogs.scaleArcsec, noise.sigma, layerOptions );
   timings.restore = Date.now() - t;

   /*
    * Diffuse step: the large smooth halo pieces, on the same channel-mean data,
    * combined with the object layer by the per-pixel maximum. The object and
    * diffuse layers are dropped as soon as the total exists (at the peak this
    * function holds the original and starless samples, the object layer, the
    * diffuse layer and the total; their array types are returned in
    * layerTypes).
    */
   let total = r.layer;
   let layerTypes = { object: ssrArrayKind( r.layer ), smooth: null, total: null };
   if ( diffuse.list !== null )
   {
      t = Date.now();
      let dOptions = { overrides: SSR_RESTORE_OVERRIDES };
      if ( diffuse.list.length > 0 )
      {
         dOptions.stars = diffuse.list;
         dOptions.starModel = starModel;
      }
      let d = StarshieldCore.diffuseLayer( O, S, W, H, noise.sigma, dOptions );
      let lim = 0.3 * noise.sigma, n03 = 0;
      for ( let q = 0, n = W * H; q < n; ++q )
         if ( d.layer[q] > lim )
            ++n03;
      layerTypes.smooth = ssrArrayKind( d.layer );
      total = StarshieldCore.maxLayers( r.layer, d.layer );
      r.layer = null;
      d.layer = null;
      diffuse.ran = true;
      diffuse.stats = d.stats;
      diffuse.above03Px = n03;
      diffuse.ms = Date.now() - t;
      diffuse.note = (diffuse.list.length > 0 ? diffuse.list.length + " stars masked" : "NO stars masked (SSR_SMOOTH_WITHOUT_GAIA)")
                     + ", adds > 0.3 sigma on " + (100 * n03 / (W * H)).toFixed( 3 ) + "% of the frame, maximum "
                     + d.stats.maxSigma.toFixed( 1 ) + " sigma at (" + d.stats.maxX + ", " + d.stats.maxY + "), "
                     + (diffuse.ms / 1000).toFixed( 2 ) + " s";
      timings.diffuse = diffuse.ms;
   }

   /*
    * Inverse scheme: the removed layer everywhere except in the star
    * footprints (the smooth non-stellar level there), combined with the object
    * layer by maxLayers. Peak: original and starless samples, object layer,
    * inverse layer, total (types in layerTypes), plus what inverseLayer
    * allocates itself.
    */
   if ( inverse.list !== null )
   {
      t = Date.now();
      let iOptions = { overrides: SSR_RESTORE_OVERRIDES };
      if ( inverse.list.length > 0 )
      {
         iOptions.stars = inverse.list;
         iOptions.starModel = starModel;
      }
      let v = StarshieldCore.inverseLayer( O, S, W, H, noise.sigma, iOptions );
      // given back as the original: the layer equals original - starless, rounded to the layer's own type
      let n = W * H, nOriginal = 0, f32 = v.layer instanceof Float32Array;
      for ( let q = 0; q < n; ++q )
      {
         let dv = O[q] - S[q];
         if ( v.layer[q] === (f32 ? Math.fround( dv ) : dv) )
            ++nOriginal;
      }
      layerTypes.smooth = ssrArrayKind( v.layer );
      total = StarshieldCore.maxLayers( r.layer, v.layer );
      r.layer = null;
      v.layer = null;
      inverse.ran = true;
      inverse.stats = v.stats;
      inverse.originalPx = nOriginal;
      inverse.smoothPx = n - nOriginal;
      inverse.ms = Date.now() - t;
      inverse.note = (inverse.list.length > 0 ? inverse.list.length + " stars masked" : "NO stars masked (SSR_SMOOTH_WITHOUT_GAIA)")
                     + "; " + (100 * nOriginal / n).toFixed( 3 ) + "% of the frame given back as the original, "
                     + (100 * (n - nOriginal) / n).toFixed( 3 ) + "% as the smooth level under the stars"
                     + ((v.stats && v.stats.wOneFraction !== undefined) ? " (fully " + (100 * v.stats.wOneFraction).toFixed( 3 ) + "%, blended "
                        + (100 * v.stats.wPartFraction).toFixed( 3 ) + "%)" : "") + ", "
                     + (inverse.ms / 1000).toFixed( 2 ) + " s";
      timings.inverse = inverse.ms;
   }

   /*
    * Compose. Mono: starless + layer, exactly as the core computes it. Colour:
    * the layer belongs to the channel mean; each channel gets the effective
    * weight layer / (mean original - mean starless), clamped to [0, 1] and 0
    * where that difference is 0: starless_c + (original_c - starless_c) * w.
    * This is exact for mono and an approximation for colour (a capped pixel
    * keeps the colour of the removed light).
    */
   // Star footprints: where the smooth step does not give the removed light back as it is (inverse: w > 0, the
   // smooth level under the stars replaces it; diffuse: inside the discs of listed stars)
   let footprints = null;
   if ( inverse.ran && inverse.stats )
      footprints = { step: "inverse", fraction: 1 - inverse.stats.wZeroFraction, discFraction: inverse.stats.invalidPx / (W * H) };
   else if ( diffuse.ran && diffuse.stats )
      footprints = { step: "diffuse", fraction: diffuse.stats.invalidPx / (W * H), discFraction: diffuse.stats.invalidPx / (W * H) };

   layerTypes.total = ssrArrayKind( total );
   t = Date.now();
   let composed;
   if ( nc == 1 )
      composed = [ StarshieldCore.composeFromLayer( star[0], total ) ];
   else
   {
      let n = W * H, wEff = new Float32Array( n );
      for ( let q = 0; q < n; ++q )
      {
         let d = O[q] - S[q], l = total[q];
         if ( l !== 0 && d !== 0 && isFinite( d ) )
         {
            let w = l / d;
            wEff[q] = (w > 1) ? 1 : ((w > 0) ? w : 0);
         }
      }
      composed = orig.map( ( a, c ) => StarshieldCore.composeRestored( a, star[c], wEff ) );
   }
   timings.compose = Date.now() - t;

   t = Date.now();
   let rect = new Rect( 0, 0, W, H );
   let resultWindow = new ImageWindow( W, H, nc, starlessWindow.bitsPerSample, starlessWindow.isFloatSample, simg.isColor,
                                       ssrUniqueViewId( sv.id + "_galaxies" ) );
   resultWindow.mainView.beginProcess( UndoFlag_NoSwapFile );
   try
   {
      for ( let c = 0; c < nc; ++c )
         resultWindow.mainView.image.setSamples( composed[c], rect, c );
   }
   finally
   {
      resultWindow.mainView.endProcess();
   }
   let solutionCopied = ssrCopySolution( resultWindow, solved );

   let weightsWindow = null;
   if ( SSR_SHOW_WEIGHTS )
   {
      weightsWindow = new ImageWindow( W, H, 1, 32, true/*float*/, false/*color*/, ssrUniqueViewId( sv.id + "_galweights" ) );
      weightsWindow.mainView.beginProcess( UndoFlag_NoSwapFile );
      try
      {
         weightsWindow.mainView.image.setSamples( r.weights, rect );
      }
      finally
      {
         weightsWindow.mainView.endProcess();
      }
      ssrCopySolution( weightsWindow, solved );
   }
   timings.window = Date.now() - t;
   timings.total = Date.now() - t0;

   // Console summary
   let st = r.stats;
   console.writeln( "<end><cbr>Starless " + sv.id + ", original " + ov.id + ": " + W + "x" + H + ", " + nc + " channel(s), "
                    + starlessWindow.bitsPerSample + "-bit " + (starlessWindow.isFloatSample ? "float" : "integer")
                    + "; astrometric solution of " + solved.mainView.id );
   ssrPrintCatalogSummary( catalogs );
   console.writeln( "Noise sigma of the original" + (nc > 1 ? " (mean of the channels)" : "") + ": " + noise.sigma.toExponential( 4 )
                    + " (median " + noise.median.toExponential( 4 ) + ", " + noise.samples + " samples)" );
   console.writeln( (stars.source == "none" ? "** " : "") + "Stars: " + stars.note );
   if ( starModel !== null )
   {
      let rCuts = SSR_MODEL_REPORT_MAGS.map( g => StarshieldCore.starCutRadius( starModel, g ).toFixed( 1 ) + " px at G " + g ).join( ", " );
      console.writeln( "Star radius model: r_cut " + rCuts + " (" + starModel.knots.length + " knots from " + starModel.stats.measured
                       + " measured stars" + (ssrModelFallback( starModel ) ? "; fallback model" : "") + ")" );
      if ( ssrModelFallback( starModel ) )
         console.warningln( "** " + SSR_TITLE + ": the star sizes could not be measured on this frame (" + starModel.stats.measured + " of "
                            + starModel.stats.input + " listed stars measured" + (starModel.fallbackReason ? "; " + starModel.fallbackReason : "")
                            + "): a fallback star size model is used instead, r_cut " + rCuts + "." );
   }
   console.writeln( "Objects in the image: " + st.processed + "; restored " + st.restored + ", nothing removed " + st.nothingRemoved
                    + ", star only " + (st.starOnly ?? 0) + ", restored with a star on them " + (st.seedStarsKept ?? 0)
                    + (st.skippedInvalid ? ", invalid " + st.skippedInvalid : "") );
   if ( starModel !== null )
      console.writeln( "Stars cut: " + st.starsCut + " (" + st.starCaps + " star-galaxy caps); neighbour guard: " + st.guardedPx
                       + " px in " + st.guardedObjects + " objects" );
   console.writeln( "Restored regions: " + st.regionAreaUnion + " px = " + (100 * st.fraction).toFixed( 4 ) + "% of the frame, grown to "
                    + st.grownAreaUnion + " px = " + (100 * st.fractionGrown).toFixed( 4 ) + "%" );
   if ( scheme == "inverse" )
      console.writeln( (inverse.ran ? "" : "** ") + "Inverse scheme (original minus the stars): " + inverse.note );
   else
      console.writeln( (runDiffuse && !diffuse.ran ? "** " : "") + "Restore scheme, diffuse halos: " + diffuse.note );
   if ( footprints !== null )
   {
      console.writeln( "Star footprints: " + (100 * footprints.fraction).toFixed( 2 ) + "% of the frame"
                       + (footprints.step == "inverse" ? " (there the smooth level under the stars replaces the original; inside the discs of"
                                                         + " listed stars " + (100 * footprints.discFraction).toFixed( 2 ) + "%)"
                                                       : " (inside the discs of listed stars: no halo light is given back there)") );
      if ( footprints.fraction > SSR_FOOTPRINT_WARN_FRACTION )
         console.warningln( "** " + SSR_TITLE + ": star footprints cover " + (100 * footprints.fraction).toFixed( 1 ) + "% of the frame, more than "
                            + (100 * SSR_FOOTPRINT_WARN_FRACTION).toFixed( 0 ) + "%: little of the frame is given back as the original (a very"
                            + " crowded field, or star sizes that could not be measured)." );
   }
   let grown = x => x.grownRadiusEqPx ?? x.radiusEqPx;
   let largest = r.rows.filter( x => x.status == "restored" ).sort( ( a, b ) => grown( b ) - grown( a ) ).slice( 0, SSR_LIST_LARGEST );
   if ( largest.length > 0 )
      console.writeln( "Largest restored regions (equivalent radius after growth, before): "
                       + largest.map( x => x.name + " " + grown( x ).toFixed( 1 ) + " (" + x.radiusEqPx.toFixed( 1 ) + ") px" ).join( ", " ) );
   console.noteln( "<end><cbr>" + resultWindow.mainView.id + ": galaxies restored in " + (timings.total / 1000).toFixed( 2 ) + " s." );

   return {
      resultWindow: resultWindow,
      weightsWindow: weightsWindow,
      weights: r.weights,
      layer: total,
      layerTypes: layerTypes,
      scheme: scheme,
      inverse: inverse,
      diffuse: diffuse,
      footprints: footprints,
      rows: r.rows,
      stats: st,
      sigma: noise,
      objects: objects,
      stars: stars,
      starModel: starModel,
      catalogs: catalogs,
      solvedFrom: solved.mainView.id,
      solutionCopied: solutionCopied,
      params: params,
      timings: timings
   };
}

// ----------------------------------------------------------------------------

/*
 * The two images, and nothing else: two view lists, one line of explanation,
 * OK and Cancel.
 */
var SsrDialog = class extends Dialog
{
   constructor( starlessWindow, originalWindow )
   {
      super();

      this.info_Label = new Label( this );
      this.info_Label.text = "Puts back the catalog galaxies that star removal (run without a mask) took from the original.";

      let labelWidth = this.font.width( "Original (with stars):" ) + 8;

      this.starless_Label = new Label( this );
      this.starless_Label.text = "Starless image:";
      this.starless_Label.minWidth = labelWidth;
      this.starless_ViewList = new ViewList( this );
      this.starless_ViewList.getMainViews();
      if ( starlessWindow && !starlessWindow.isNull )
         this.starless_ViewList.currentView = starlessWindow.mainView;
      this.starless_Sizer = new HorizontalSizer;
      this.starless_Sizer.spacing = 6;
      this.starless_Sizer.add( this.starless_Label );
      this.starless_Sizer.add( this.starless_ViewList, 100 );

      this.original_Label = new Label( this );
      this.original_Label.text = "Original (with stars):";
      this.original_Label.minWidth = labelWidth;
      this.original_ViewList = new ViewList( this );
      this.original_ViewList.getMainViews();
      if ( originalWindow && !originalWindow.isNull )
         this.original_ViewList.currentView = originalWindow.mainView;
      this.original_Sizer = new HorizontalSizer;
      this.original_Sizer.spacing = 6;
      this.original_Sizer.add( this.original_Label );
      this.original_Sizer.add( this.original_ViewList, 100 );

      this.ok_Button = new PushButton( this );
      this.ok_Button.text = "OK";
      this.ok_Button.onClick = function()
      {
         this.dialog.ok();
      };
      this.cancel_Button = new PushButton( this );
      this.cancel_Button.text = "Cancel";
      this.cancel_Button.onClick = function()
      {
         this.dialog.cancel();
      };
      this.buttons_Sizer = new HorizontalSizer;
      this.buttons_Sizer.spacing = 6;
      this.buttons_Sizer.addStretch();
      this.buttons_Sizer.add( this.ok_Button );
      this.buttons_Sizer.add( this.cancel_Button );

      this.sizer = new VerticalSizer;
      this.sizer.margin = 8;
      this.sizer.spacing = 6;
      this.sizer.add( this.info_Label );
      this.sizer.add( this.starless_Sizer );
      this.sizer.add( this.original_Sizer );
      this.sizer.addSpacing( 4 );
      this.sizer.add( this.buttons_Sizer );

      this.windowTitle = SSR_TITLE;
      this.adjustToContents();
   }

   // The window of the view selected in a view list, or null.
   selectedWindow( viewList )
   {
      let view = viewList.currentView;
      return (view && !view.isNull) ? view.window : null;
   }
};

function ssrMain()
{
   console.show();
   console.writeln( "<end><cbr><br><b>" + SSR_TITLE + " " + SSR_VERSION + "</b> (core " + StarshieldCore.version + ")" );
   console.flush();
   let defaults = ssrDefaultWindows();
   let starless = defaults.starless, original = defaults.original;
   if ( CoreApplication.automationMode )
      console.writeln( "Automation mode, no dialog: starless " + (starless ? starless.mainView.id : "(none)")
                       + ", original " + (original ? original.mainView.id : "(none: " + defaults.candidates.length + " candidates)") );
   else
   {
      let dialog = new SsrDialog( starless, original );
      if ( !dialog.execute() )
      {
         console.writeln( "Canceled." );
         return;
      }
      starless = dialog.selectedWindow( dialog.starless_ViewList );
      original = dialog.selectedWindow( dialog.original_ViewList );
   }
   try
   {
      let result = ssrRestore( starless, original );
      if ( result !== null )
      {
         if ( result.weightsWindow )
            result.weightsWindow.show();
         result.resultWindow.show();
      }
   }
   catch ( error )
   {
      console.criticalln( "<end><cbr>*** " + SSR_TITLE + ": " + error.message );
   }
   console.flush();
}

#ifndef SSR_LIBRARY
ssrMain();
#endif
