# cfuzzyjoin

Join records whose keys are similar rather than equal. `cfuzzyjoin` replaces
three community commands, with their syntax and results:

| Subcommand | Replaces | What it does |
|------------|----------|--------------|
| `cfuzzyjoin link` | `reclink` (Michael Blasnik) | The best fuzzy match of each master record, scored from several variables |
| `cfuzzyjoin match` | `matchit` (Julio D. Raffo) | Every pair of similar strings of two datasets, or the similarity of two columns |
| `cfuzzyjoin group` | `strgroup` (Julian Reif) | Groups of similar values of a string variable (Levenshtein distance) |

`cfuzzyjoin` is pinned to `reclink` 1.7, `matchit` 1.5.2 and `strgroup`
1.0.4, all from SSC. See [Attribution](../ATTRIBUTION.md#cfuzzyjoin).

## Quick start

```stata
clear
input str20 company
"Acme Inc"
"Acme Inc."
"Beta"
end
cfuzzyjoin group company, generate(company_group) threshold(0.2)
list
```

The first two companies get the same number: they differ by one character out of
eight, within the threshold of 0.2.

## Syntax

```text
* record linkage (reclink)
cfuzzyjoin link varlist using filename, idmaster(varname) idusing(varname) gen(newvar) ///
    [wmatch(numlist) wnomatch(numlist) orblock(varlist|none) required(varlist) ///
     exactstr(varlist) exclude(filename) minscore(#) minbigram(#) uvarlist(varlist) ///
     uprefix(string) _merge(newvar) debug(filename) compat(reclink) verbose threads(#)]

* similarity join of two datasets (matchit)
cfuzzyjoin match idmaster txtmaster using filename, idusing(varname) txtusing(varname) ///
    [similmethod(simfunc) score(jaccard|simple|minsimple) weights(simple|root|log) ///
     wgtfile(filename) threshold(#) stopwordsauto swthreshold(#) diagnose ///
     generate(newvar) override time flag(#) keepmata strictweights compat(matchit) verbose threads(#)]

* similarity of two columns (matchit without using)
cfuzzyjoin match varname1 varname2 [, similmethod(simfunc) score() weights() wgtfile(filename) ///
    generate(newvar) time flag(#) keepmata compat(matchit) verbose threads(#)]

* groups of similar strings (strgroup)
[by varlist:] cfuzzyjoin group varname [if] [in], generate(newvar) threshold(#) ///
    [normalize(shorter|longer|none) first noclean longtext force compat(strgroup) verbose threads(#)]
```

## link: record linkage

For each observation in memory (the master data), `cfuzzyjoin link` finds the
records of the using file most similar to it on the variables of *varlist*.
Each variable is scored from 0 to 1. Strings are scored with reclink's bigram
comparator: the share of the master string's bigrams found in the using
string, with Winkler's bonus when the strings start alike. Numeric variables
and the variables in `exactstr()` score 1 if equal and 0 if not. The scores
become agreement and disagreement weights (`wmatch()`, `wnomatch()`), with a
sharp change at `minbigram()`, and the score of a pair is agreement /
(agreement + disagreement). Do not use negative `wnomatch()` weights: they are
accepted, as in `reclink`, but the scores can then exceed 1. A master record equal to a using record on every
variable is a perfect match (score 1), and that using record is not compared
with other master records. The match is the using record with the highest
score above `minscore()`; if several tie, all are kept.

The compiled command expands abbreviations and wildcards in `exactstr()`
against the master data. Every selected variable must be a string matching
variable. Unknown names stop the command. With `compat(reclink)`, the
reference can silently ignore an entry that is not a full matching name.

`idusing()` must have a name that no variable in the master data has, including
`idmaster()` (error 110). If both files call their identifier `id`, rename one
before linking.

The result keeps every master observation and adds:

| Variable | Content |
|----------|---------|
| `gen()` | The score (`float`, `%5.4f`); missing without a match |
| `idusing()` | The identifier of the matched using record |
| `U`*name* | Each matching variable of the using file, after its master counterpart (`uprefix()` changes the prefix) |
| other using variables | With their labels, formats, notes and characteristics, unless the master has a variable of that name, which keeps its values but may get a wider storage type, as with `merge` |
| `_merge` | 3 matched, 1 not matched (`_merge()` renames it) |

The result is sorted by `idusing()`, as `reclink` leaves it: the unmatched master
observations are last when `idusing()` is numeric and first when it is a string. A master record that ties between several using
records appears once for each. When ties expand the output, the command
reports the master and result row counts.

Use `compat(reclink)` on `link` to reproduce the installed `reclink`'s
sort-dependent pairing. For example, two master records and three using
records with the same name produce six rows by default and three under
`reclink`'s many-to-many merge. The option runs `reclink` with its speed,
order, file handling and results. It checks for an existing `debug()` file
first. The ctools timing options and returned counts apply only to the
compiled mode.

`debug(filename)` saves the matched identifiers and scores, sorted by
`idmaster()`. A filename without an extension gets `.dta`. Existing files
are never replaced, and a failed debug save restores the original master
data in memory.

**Blocking** saves comparisons: `orblock()` compares a master record only with
using records that equal it on at least one of the listed variables (the
default when *varlist* has four or more variables; `orblock(none)` turns it
off), and `required()` only with those that equal it on all of the listed
variables. `exclude()` leaves out the records of earlier matches, so that a
fast, strict pass can be followed by a slower one on what is left.

## match: similarity joins

Each string becomes a vector of grams, chosen by `similmethod()`:

| `similmethod()` | Grams of "John Smith" |
|-----------------|-----------------------|
| `bigram` (default) | `Jo oh hn n␣ ␣S Sm mi it th` |
| `ngram, 3` | `Joh ohn hn␣ n␣S ␣Sm Smi mit ith` |
| `ngram_circ, 3` | the same plus `th␣ h␣J ␣Jo` (the end wraps to the start) |
| `token` | `John Smith` |
| `cotoken`, `scotoken` | pairs of consecutive tokens (`John Smith`), and with `scotoken` the tokens too |
| `firstgram, 3` | `Joh Smi` |
| `tkngram, 3` | the tokens and the 3-grams |
| `soundex`, `soundex_nara` | `J525` |
| `soundex_fk`, `soundex_ext` | the full soundex key `J5253`; its prefixes `J5 J52 J525 J5253` |
| `nysiis_fk` | `JANSNAT` |
| `token_soundex`, `tokenwrap, "f"` | a phonetic key of each token (`J500 S530`) |

The phonetic methods (`soundex` and its variants, `nysiis_fk`, `token_soundex`,
`tokenwrap`) ignore the case of ASCII letters; the others are case sensitive.

The similarity of two vectors with dot product *N* and squared norms *D1*,
*D2* is `score(jaccard)` *N*/√(*D1·D2*) (default), `score(simple)`
2*N*/(*D1*+*D2*) or `score(minsimple)` *N*/min(*D1*,*D2*). `weights()` lets
rare grams count more: each gram is weighted by 1/*f*, 1/√*f* or
1/(log *f* + 1) of its frequency *f* in both string variables (or in
`wgtfile()`). `stopwordsauto` drops grams more frequent than `swthreshold()`
per observation.

With `using`, every pair sharing a gram and scoring at least `threshold()`
(default 0.5) is kept, and the pairs replace the data in memory:
*idmaster*, *txtmaster*, `idusing()`, `txtusing()` and the score
(`similscore`, or `generate()`), with the storage types `compress` would give
them, as in `matchit`. The pairs come in master order and, within a master
string, in using order. Without `using`, the score of the two variables of
each observation is added as a new `double` variable; `threshold()`,
`stopwordsauto`, `swthreshold()` and `diagnose` then have no effect.

## group: groups of similar strings

Two strings match when their Levenshtein distance (in bytes, each edit costing
1), divided by a normalizing length, is at most `threshold()`.
`normalize(shorter)`, the default, divides by the length of the shorter
string, `normalize(longer)` by the longer one, and `normalize(none)` not at
all, so that the threshold is a number of edits. As in `strgroup`,
`threshold()` is rounded to seven decimal places. Groups are sets of strings
joined by chains of matches, numbered from 1 in order of their first
observation. With `by`, groups are formed within by-groups and numbered one
by-group after another; with `first`, strings are also split by their first
letter (other characters, then a to z), as in `strgroup`. Leading and trailing
blanks are removed first unless `noclean` is specified; missing and blank
strings get a missing group.

## Examples

These are independent templates. The first two use your own datasets
with the indicated variables. The last two require the named columns
in memory. For a sequence that creates its inputs, see `help cfuzzyjoin`.

```stata template
* Link two lists of firms on name, address and ZIP code
use firms_a, clear
cfuzzyjoin link name address zip using firms_b, idmaster(id) idusing(rid) gen(score) ///
    wmatch(10 8 2) wnomatch(8 4 1)

* Every pair of names at least 0.7 similar (bigrams), weighting rare grams more
use names_a, clear
cfuzzyjoin match id name using names_b, idusing(rid) txtusing(rname) threshold(0.7) weights(log)

* Similarity of two columns with trigrams
cfuzzyjoin match name1 name2, similmethod(ngram, 3) generate(sim3)

* Group spellings of firm names within states
bysort state: cfuzzyjoin group name, generate(firm) threshold(0.2)
```

## Stored results

| Subcommand | `r()` |
|---|---|
| `link` | `r(N)` observations in the result; `r(matched)`, `r(perfect)`, `r(unmatched)` master observations with a match, with a perfect match and without one |
| `match` with `using` | `r(N)` pairs; with `weights()` and `wgtfile()`, `r(N_imputed)` distinct grams that `wgtfile()` lacks |
| `group` | `r(N)` strings grouped, `r(groups)` groups, `r(distinct)` distinct strings, counted within each by-group |

With `compat()` or a custom `matchit` function, the original command runs. It
stores no results, and `verbose` and `threads()` have no effect.

## Results compared with the original commands

`cfuzzyjoin` gives the results of the original commands, except as listed
under [Differences](#differences-from-the-original-commands) below.

- **link**: the same scores, matches and variables as `reclink`. As in
  `reclink`, master strings are trimmed and runs of blanks become one blank
  (tabs are kept) before they are compared.
- **match**: the same pairs, scores, variable names (including `matchit`'s
  renaming of clashing names) and storage types as `matchit`; with
  `weights()`, scores can differ by up to about 1e-13 (relative).
- **group**: the group numbers of `strgroup`.

Results do not depend on the number of threads.

## Differences from the original commands

- **link**:
  - When several using records share the value combination that best matches
    several master records, each master record is paired with every such using
    record; `reclink`'s many-to-many `merge` pairs them off in an order that
    depends on the sort.
  - Master strings may contain double quotes; `reclink` exits with error 132.
  - Equal numbers that are not integers agree; `reclink` compares a `float`
    such as 0.1 with the text of its value and scores the pair as disagreeing.
  - A master record whose or-blocking strings are all empty has no
    candidates; `reclink` exits with a syntax error.
  - `wnomatch()` weights must be numbers.
  - `cfuzzyjoin link` stores results in `r()`.
- **match** accepts a filename without `.dta`. If a weighted join needs
  grams absent from `wgtfile()`, each gets frequency 1. The command reports
  the number of distinct imputations in `r(N_imputed)`. Add `strictweights`
  to reject an incomplete file before publishing results. This requires
  `weights()` and `wgtfile()` on a compiled join without `stopwordsauto`.
  The latter augments the frequencies from the data. The compiled method
  renames colliding output names and ranks common grams under `diagnose`.
  With `compat(matchit)` the installed command handles progress (`flag()`),
  timestamps, `diagnose` and `keepmata`. Retained data objects follow that
  version. The wrapper releases its callback pointers on success and on
  error so a later `clear all` can unload the code. The compiled method prints start and end times
  under `time`. Choose distinct output names before calling the original.
- **group**: blanks are trimmed unless `noclean`, as `strgroup`'s help file
  describes; `strgroup` 1.0.4 never trims (its `noclean` has no effect). Blank
  strings get a missing group. There is no 10,000-observation limit (`force`
  is accepted) and no warning about duplicate values. When no observation is
  selected, the new variable is all missing (`strgroup` exits with error 198).
  `strgroup`'s plugin reads only the first 244 bytes of each string;
  `cfuzzyjoin group` compares whole strings, so strings longer than that can
  be grouped differently.

`cfuzzyjoin match` reads and returns complete text `strL` values, including
strings beyond 2,045 bytes. `link` uses full text for blocking and scoring,
including repeated bigrams beyond 65,535 bytes, and compares at most 64 variables
(error 103). Keep `idusing()` within 2,045 bytes. Specify `longtext` on `group` to
compare strings longer than 2,045 bytes. The default rejects them because edit-distance costs can grow
rapidly with length. Use `by:` or `first` where partitions make sense.
`compat(strgroup)` runs the installed original with its cleaning, truncation,
duplicate and `force` rules. It cannot be combined with `longtext`.
Binary matching strings are not supported. Custom `simf_`, `score_` and
`weight_` Mata callbacks, including custom token wrappers, use the installed
`matchit`; built-in methods continue to use the compiled path.

## Performance

`benchmarks/cfuzzyjoin.do` times each original command and its
subcommand on the same generated firm names with typos (two or three words
from a vocabulary of 25 syllables; 40% with a deleted, doubled or swapped
byte): `strgroup` with `threshold(0.2)`, `matchit` (two datasets) with
`threshold(0.6)`, and `reclink` on name, city and ZIP code with
`wmatch(10 2 4) wnomatch(8 1 2)` and no blocking. Each command ran once, cfuzzyjoin after an
untimed warm-up, on an Apple M4 Pro with four Stata/MP processors and 12 ctools threads.
The timer resolves 1 ms, so ratios based on times below 10 ms are imprecise.

| Original | Observations | Original | cfuzzyjoin | Speedup |
|---|---:|---:|---:|---:|
| `reclink` | 1,000 | 3.048 s | 0.004 s | 762× |
| `reclink` | 2,000 | 11.850 s | 0.006 s | 1,975× |
| `reclink` | 5,000 | 33.567 s | 0.021 s | 1,598× |
| `matchit` | 1,000 | 9.731 s | 0.003 s | 3,244× |
| `matchit` | 2,000 | 36.614 s | 0.004 s | 9,154× |
| `matchit` | 5,000 | 232.745 s | 0.010 s | 23,274× |
| `strgroup` | 1,000 | 0.067 s | < 0.001 s | > 67× |
| `strgroup` | 2,000 | 0.257 s | 0.001 s | 257× |
| `strgroup` | 5,000 | 1.662 s | 0.002 s | 831× |

Observations are per dataset. At 50,000 observations per dataset, the benchmark
times ctools alone. `cfuzzyjoin group` took 0.042 s, `cfuzzyjoin match` took 0.774 s, and
`cfuzzyjoin link` with `required(city)` took 0.284 s.
