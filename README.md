# Guardian of the Galaxies

A PixInsight script that gives galaxies back after star removal.

StarNet2 often takes small galaxies for stars and removes them, and it dims
the halos of large ones. This script compares the starless image with the
original and returns everything that is not a star: the result is the original
image minus the stars.

The pictures show what is missing from the image after StarNet2 alone, and
after this script: only the stars should be there.

Small galaxies:

![Small galaxies: the original, what StarNet2 removed, what is removed after the script](images/m84-small-galaxies.jpg)

Halos stay intact as well. Outside the footprints of the stars the result is
the original image, pixel for pixel, so the faint outer parts of galaxies are
not dimmed or patched:

![Halo of a galaxy: the original, what StarNet2 removed, what is removed after the script](images/m84-halo.jpg)

![Tidal tail of a galaxy: the original, what StarNet2 removed, what is removed after the script](images/m84-disturbed.jpg)

StarNet2 works in tiles and sometimes takes rectangular patches out of a
large halo. They come back too:

![Rectangular patches in a large halo: the original, what StarNet2 removed, what is removed after the script](images/m84-patches.jpg)

![A rectangular patch next to a large galaxy: the original, what StarNet2 removed, what is removed after the script](images/m84-patches-2.jpg)

## Requirements

- PixInsight 1.9 (tested on 1.9.6, Windows).
- The original image and its starless version, same size. One of them must
  have an astrometric solution (ImageSolver).
- A local Gaia DR3 database configured in the Gaia process. Without it only
  the catalogued galaxies are returned.
- Internet access for the galaxy catalogues (PGC and SGA-2020 through
  VizieR); offline only NGC/IC galaxies are known.

## Install

In PixInsight: Resources > Updates > Manage Repositories > Add, enter

    https://raw.githubusercontent.com/naixx/GuardianOfTheGalaxies/main/updates/

then Resources > Updates > Check for Updates and restart. The repository is
not signed, so PixInsight asks for confirmation. The script appears under
Script > Utilities.

Or by hand: copy the `src/scripts/GuardianOfTheGalaxies` folder anywhere and
run the script with Script > Execute Script File.

## Use

1. Run StarNet2 on a copy of the image, without a mask, with the smallest
   stride.
2. Run the script and pick the starless image and the original.
3. A new window `<starless>_galaxies` appears. The two source images are not
   changed.

To check the result, subtract it from the original: what is left should be
stars only.

## Limits

- Tested on monochrome linear frames at about 2 arcsec/pixel: galaxy fields,
  a reflection nebula and a narrowband frame of a dense star field.
- A faint star sitting on the steep slope of a bright galaxy may stay in the
  image.
- Stars fainter than the Gaia database limit are recognised by shape only.

## License

GNU Affero General Public License v3.0 or later, see `LICENSE`.
