# cgeonear

Find nearest neighbors and compute geodetic distances. `cgeonear` combines
Robert Picard's `geonear` and `geodist` in one command, with their syntax and
results.

`cgeonear` is pinned to `geonear` 2.0.3 (September 4, 2019) and `geodist`
1.1.0 (June 18, 2019). See [Attribution](../ATTRIBUTION.md#cgeonear).

## Quick start

```stata
clear
input double(lat1 lon1 lat2 lon2)
42.36 -71.06 40.71 -74.01
34.05 -118.24 37.77 -122.42
end
cgeonear lat1 lon1 lat2 lon2, generate(km)
list
```

## Overview

`cgeonear` has two forms. With a using file (or `neighbors()`), it works as
`geonear`: for each base location in memory, it finds the `nearcount()`
nearest locations in the using file and, in long form, also every location
within a given distance. With four coordinates, it works as `geodist`: it
computes the distance between two points in every observation, or between two
given points.

Distances are geodetic, the length of the shortest path along the surface of
a model of the earth: great-circle distances on a sphere (haversine formula)
or distances on a reference ellipsoid (Vincenty's formula). As in `geonear`
and `geodist`, the nearest-neighbor form uses the sphere by default and the
distance form the WGS 1984 ellipsoid.

## Syntax

```stata
* nearest neighbors (geonear)
cgeonear baseid baselat baselon using nborfile, neighbors(nborid nborlat nborlon) ///
    [wide long nearcount(#) ignoreself genstub(str) within(#) limit(#) ///
    miles radius(#) ellipsoid a(#) f(#) ops(#) report(#) maxbases(str) ///
    compat(geonear) threads(#) verbose]

* distances (geodist)
cgeonear lat1 lon1 lat2 lon2 [if] [in], generate(newvar) [miles sphere radius(#) ///
    ellipsoid(#1,#2) maxiter(#) threads(#) verbose]
cgeonear lat1 lon1 lat2 lon2 [, miles sphere radius(#) ellipsoid(#1,#2) maxiter(#)]
```

Coordinates are signed decimal degrees, positive north and east. In the
distance form each coordinate is a numeric variable, a numeric scalar or a
number; with no variable, `cgeonear` displays the distance and returns
`r(distance)` (and `r(iterations)` on the ellipsoid).

## Nearest-neighbor options

| Option | Description |
|--------|-------------|
| `compat(geonear)` | Run the installed `geonear` for its identifier support, ordering and progress reports |
| `wide` | One pair of variables per neighbor, added to the data in memory (the default) |
| `long` | Replace the data with one observation per base and neighbor |
| `nearcount(#)` | The `#` nearest neighbors (default 1; `0` in long form with `within()`) |
| `ignoreself` | Ignore the neighbor with the base's identifier |
| `genstub(str)` | Wide form: name the variables `str`, `km_to_str` (default `nid`) |
| `within(#)` | Long form: also every neighbor within `#` km (miles with `miles`) |
| `limit(#)` | Long form: keep at most the `#` nearest neighbors per base |
| `miles` | Distances in miles |
| `radius(#)` | Sphere radius in km (default 6371) |
| `ellipsoid` | WGS 1984 ellipsoid |
| `a(#) f(#)` | Another ellipsoid: semi-major axis (m), reciprocal of the flattening |
| `ops(#)`, `report(#)`, `maxbases()` | `geonear`'s region size and progress reports; accepted, no effect |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the summary |

For `strL` neighbor identifiers use `compat(geonear)` in either form,
including IDs longer than 2,045 bytes. For `strL` base identifiers use
`long compat(geonear)`. Wide output requires a numeric or fixed-string
base key. This explicit mode uses the installed command's speed, tie rules,
and metadata handling. Supply only `geonear` options and omit `threads()`
and `verbose`. Other calls use the compiled engine.

## Distance options

| Option | Description |
|--------|-------------|
| `generate(newvar)` | The new variable of distances (required when a coordinate is a variable) |
| `miles` | Distances in miles |
| `sphere` | Great-circle distances (the default is the WGS 1984 ellipsoid) |
| `radius(#)` | Great-circle distances on a sphere of radius `#` km |
| `ellipsoid(#1,#2)` | Another ellipsoid: semi-major axis (m), reciprocal of the flattening |
| `maxiter(#)` | Bound on Vincenty's iterations (default 25; undocumented in `geodist`) |
| `threads(#)`, `verbose` | As above (with `generate()`) |

## Examples

```stata
* The nearest other cell tower of each tower
use cell, clear
cgeonear ctid ctlat ctlon using cell.dta, neighbors(ctid ctlat ctlon) ignoreself

* The nearest tower and every tower within 5 km of each block group
use blockgroups, clear
cgeonear bgid bglat bglon using cell.dta, neighbors(ctid ctlat ctlon) long within(5)

* The three nearest block groups of each tower, on the ellipsoid, in miles
use cell, clear
cgeonear ctid ctlat ctlon using blockgroups.dta, n(bgid bglat bglon) near(3) ///
    genstub(bg) ellipsoid miles

* Distances to a fixed point, and between two points
cgeonear 42.265837 -83.748696 lat lon, generate(d)
cgeonear 42.265837 -83.748696 42.207667 -83.356022, miles
```

## What the nearest-neighbor form gives

**Wide form.** For one neighbor the new variables are `nid` and `km_to_nid`;
for several, `nid1 km_to_nid1 nid2 km_to_nid2 ...`, nearest first. The
identifiers have `nborid`'s storage type. All observations of a base
identifier get its neighbors, including observations whose coordinates are
missing. Observations with a missing identifier, or with an identifier that
has no coordinates, get missing values. The data are then sorted by `baseid`.

**Long form.** The data become one observation per base location and
neighbor, with `baseid`, `nborid` and `km_to_nborid`, sorted by `baseid`,
distance and `nborid`. As in `geonear`, a neighbor at distance 0 (the same
place) is always included, `within()` and `nearcount()` combine (a neighbor
that meets either is kept), and `limit()` then keeps the nearest.

**Ties.** Neighbors at the same distance are ranked by ascending `nborid`,
the order `geonear` documents.

**Metadata.** The long-form result keeps the base data's label, notes and
characteristics and the attributes of `baseid` and `nborid` (formats, variable
and value labels, notes, characteristics). As in `geonear`, other value labels
(those of the location variables, and labels no variable uses) are dropped.
The using file's dataset notes are added, without duplicates, and its dataset
characteristics are added where the base data have none. As in `geonear`, the
wide form merges only the dataset notes and characteristics in this way.

**Errors.** Base and neighbor locations are checked as `geonear` checks them,
with its messages and return codes: identifiers whose coordinates differ
(r(459)), no location (r(459)), string coordinates (r(7)), coordinates out of
range (r(198)), fewer neighbors than `nearcount()` needs (r(2001)). A failure
leaves the data as they were.

## Differences from geonear and geodist

- Wide form: existing master result columns retain their values and metadata,
  as in `geonear`. Only absent result columns are added. A note and
  `r(skipped)` list existing columns that have no fresh results.
- Wide form: observations of one `baseid` keep their order. Data already
  sorted by `baseid` are left in order; other data are sorted by `baseid`, and
  the sort marker is set. `geonear` leaves ties in no particular order and
  clears the sort marker.
- Ties are always ranked by `nborid`. In wide form with `nearcount()` above 1
  or `ignoreself`, `geonear` can rank neighbors at the same distance but at
  different places by their distance from the middle of its region instead.
- With `ellipsoid` in wide form, `geonear` measures some pairs from the
  neighbor to the base, and Vincenty's formula is not symmetric in its last
  digits: such distances differ by up to about 2e-13 relative.
- A neighbor whose Vincenty distance does not converge (nearly antipodal
  points) ranks after every other; `geonear` can then return one neighbor
  twice in wide form.
- The compiled path rejects `strL` identifiers (error 106 for a wide-form base identifier, as in `geonear`; error 109 otherwise), and `f()` must be greater than 1.
- `cgeonear` shows the threads used where `geonear` shows its number of
  regions, and no progress lines.
- `verbose` inspects an extra candidate where needed. `r(tied_bases)`
  counts distinct bases with a distance tie across the last retained rank.
  `r(failed_pairs)` counts retained base-neighbor pairs for which Vincenty's
  calculation failed. Repeated observations of one base count once. These
  diagnostics concern the compiled search. Use `compat(geonear)` for the
  original region ordering and its convergence behavior.
- Distance form: none known. The undocumented `maxiter()` behaves as in
  `geodist`, including its scalar-mode report of a failure when the iteration
  converges on its last pass.

## Accuracy

The nearest-neighbor form gives the same results as `geonear`, except in the
wide-form ellipsoid case above. The distance form gives the same distances as
`geodist`, except for a few in 10,000 that differ by one or two units in the
last place.

## Performance

Only the three neighbor variables are read from the using file, in a frame of
their own on Stata 16 or later.

Memory: about 40 bytes per base location and 95 per neighbor location while
the search runs (plus the text of string identifiers), 4 bytes per
observation of the master data, and the results (12 bytes per neighbor of
each base in wide form, 16 per pair in long form).

In wide form, data that are not already sorted by `baseid` are sorted after
the search, which added about 0.3 s at 10M observations with 20 variables.

The README speedups come from the benchmark profile, which runs both commands
on its 20-variable datasets (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#compare-nearest-neighbors-and-distances)):
the nearest of `N`/200 places for every observation, and one ellipsoid
distance per observation. Smallest time of three passes, StataNow 19.5 MP with
4 processors for `geonear` and `geodist`, 16 threads for ctools, on a machine
shared with other work:

| Stata command | Observations | Stata | `cgeonear` | Speedup |
|---------------|-------------:|------:|-----------:|--------:|
| `geonear` | 1M | 37.3 s | 0.086 s | 433× |
| `geonear` | 10M | 357 s | 0.78 s | 455× |
| `geodist` | 1M | 1.73 s | 0.038 s | 45× |
| `geodist` | 10M | 17.1 s | 0.27 s | 63× |
| `geodist` | 25M | 43.7 s | 0.72 s | 61× |

`geonear` is not run at 25M (it takes over ten minutes there).
