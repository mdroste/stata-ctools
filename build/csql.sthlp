{smcl}
{* *! version 1.7.1 20261227}{...}
{viewerjumpto "Syntax" "csql##syntax"}{...}
{viewerjumpto "Description" "csql##description"}{...}
{viewerjumpto "Options" "csql##options"}{...}
{viewerjumpto "Remarks" "csql##remarks"}{...}
{viewerjumpto "The data in memory and Stata datasets" "csql##tables"}{...}
{viewerjumpto "The session" "csql##session"}{...}
{viewerjumpto "Storing rows in the data" "csql##store"}{...}
{viewerjumpto "Frames" "csql##frames"}{...}
{viewerjumpto "Types" "csql##types"}{...}
{viewerjumpto "Labels and formats" "csql##labels"}{...}
{viewerjumpto "Data larger than memory" "csql##large"}{...}
{viewerjumpto "Stata functions in SQL" "csql##functions"}{...}
{viewerjumpto "Writing SQL in Stata" "csql##sql"}{...}
{viewerjumpto "Installing DuckDB" "csql##install"}{...}
{viewerjumpto "Examples" "csql##examples"}{...}
{viewerjumpto "Stored results" "csql##results"}{...}
{viewerjumpto "Acknowledgments" "csql##acknowledgments"}{...}
{title:Title}

{phang}
{bf:csql} {hline 2} SQL queries on Stata data and on Parquet, CSV, JSON and .dta files, through DuckDB


{marker syntax}{...}
{title:Syntax}

{phang2}
Run a query, and list its result, load it, or save it

{p 12 16 2}
{cmd:csql} [{varlist}] {ifin} [{cmd:using} {it:{help filename}}]{cmd:,} {opt q:uery(sql)} [{it:options}]

{p 12 16 2}
{cmd:csql} [{varlist}] {ifin} [{cmd:using} {it:{help filename}}]{cmd:,} {opt f:ile(filename)} [{it:options}]

{phang2}
End the session (its tables, views and settings)

{p 12 16 2}
{cmd:csql,} {opt close}

{phang2}
Install DuckDB, or show the version in use

{p 12 16 2}
{cmd:csql,} {opt inst:all} [{opt replace} {opt from(location)} {opt lib:rary(filename)}]

{p 12 16 2}
{cmd:csql,} {opt vers:ion} [{opt lib:rary(filename)}]

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Query}
{p2coldent:* {opt q:uery(sql)}}the SQL to run: one statement or several separated by semicolons{p_end}
{p2coldent:* {opt f:ile(filename)}}read the SQL from {it:filename} instead{p_end}
{synopt:{opt args(values)}}values for the parameters {cmd:$1}, {cmd:$2}, ... (or {cmd:?}) of the statements{p_end}

{syntab:Result}
{synopt:{opt clear}}replace the data in memory with the rows of the last statement{p_end}
{synopt:{cmd:frame(}{it:name} [{cmd:, replace}]{cmd:)}}load those rows into frame {it:name} instead{p_end}
{synopt:{opt gen:erate}}store them in new variables, each row in the observation its {cmd:_n} names{p_end}
{synopt:{opt replace}}store them as {opt generate} does, replacing the values of existing variables too{p_end}
{synopt:{cmd:saving(}{it:filename} [{cmd:,} {it:saveopts}]{cmd:)}}save those rows to a .dta, .parquet, .csv or .json file{p_end}
{synopt:{opt sca:lar(names)}}store the first row's values in scalars{p_end}
{synopt:{opt loc:al(names)}}store the first row's values in local macros{p_end}
{synopt:{opt mat:rix(name)}}store the rows in a matrix{p_end}
{synopt:{opt expl:ain}}show how the last statement runs ({cmd:EXPLAIN ANALYZE}) instead of its rows{p_end}
{synopt:{opt row:s(#)}}rows to list when the result is neither loaded nor saved; default is {cmd:rows(20)}{p_end}
{synopt:{opt nolab:el}}do not carry variable and value labels into the result{p_end}
{synopt:{opt nodate:time}}read {cmd:%td}, {cmd:%tc}, {cmd:%tm}, {cmd:%tq}, {cmd:%th} and {cmd:%tw} variables as numbers, not as SQL dates and timestamps{p_end}
{synopt:{opt strl(#)}}store strings longer than {it:#} bytes as strL; default is {cmd:strl(2045)}{p_end}

{syntab:Engine}
{synopt:{opt data:base(filename)}}attach a DuckDB database file for this call, as the default database{p_end}
{synopt:{opt read:only}}attach {opt database()} read-only{p_end}
{synopt:{opt mem:ory(limit)}}DuckDB's memory limit for this call, such as {cmd:memory(16GB)}; default is 80% of RAM{p_end}
{synopt:{opt temp:dir(path)}}where DuckDB spills data that do not fit in memory{p_end}
{synopt:{opt thr:eads(#)}}maximum number of threads, default is the {help ctools##threads:ctools setting}{p_end}
{synopt:{opt lib:rary(filename)}}the DuckDB library to use{p_end}
{synopt:{opt verb:ose}}display a timing breakdown{p_end}
{synopt:{opt noprog:ress}}do not show the progress of long statements{p_end}
{synoptline}
{p 4 6 2}* {opt query()} or {opt file()} is required.{p_end}

{synoptset 28}{...}
{p2col:{it:saveopts}}Description{p_end}
{synoptline}
{synopt:{opt replace}}overwrite an existing file{p_end}
{synopt:{opt part:ition(names)}}write a folder of files, one per value of the columns {it:names}{p_end}
{synopt:{opt comp:ression(name)}}Parquet, CSV and JSON: {cmd:zstd}, {cmd:snappy}, {cmd:gzip}, ...{p_end}
{synopt:{opt rowgroup:size(#)}}Parquet: rows per row group{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:csql} runs SQL in {browse "https://duckdb.org":DuckDB}, an analytical
database engine that works inside the Stata process. It needs no server,
Python or R: DuckDB is one library file, which {cmd:csql, install} downloads
once (see {help csql##install:Installing DuckDB}).

{pstd}
A query can read the data in memory, Stata datasets on disk, and Parquet, CSV
and JSON files, singly or many at a time, and join them. DuckDB reads only the
columns and row groups a query needs, runs on several threads (see
{opt threads()}), and moves aggregations, joins and sorts that do not fit in
memory to disk. Files much larger than memory can therefore be filtered,
aggregated and joined, and only the result, which must fit, is loaded into Stata.

{pstd}
The rows of the last statement are listed in the Results window (the first
{opt rows()} of them), loaded into memory with {opt clear} or into another
frame with {opt frame()}, saved with {opt saving()}, or stored in the data in
memory with {opt generate} or {opt replace}, each row in the observation its
column {cmd:_n} names. A saved Parquet, CSV or JSON file is written by DuckDB
as the rows are produced, so it may be larger than memory.

{pstd}
DuckDB stays open from the first {cmd:csql} call of a Stata session until
{cmd:csql, close}: tables, views, settings, attached databases and loaded
extensions made by one call are there for the next (see
{help csql##session:The session}).

{pstd}
SQL names a query's tables in its {cmd:FROM} clause:

{p2colset 9 36 38 2}{...}
{p2col:{cmd:stata}}the data in memory{p_end}
{p2col:{cmd:stata_n}}the data in memory, with the observation number {cmd:_n} as its first column{p_end}
{p2col:{cmd:data}}the {cmd:using} file; the data in memory when there is no {cmd:using} file{p_end}
{p2col:{cmd:frames.}{it:name}}frame {it:name} (Stata 16 and later){p_end}
{p2col:{cmd:stata_vars}, {cmd:stata_labels}, {cmd:stata_chars}}the variables, value labels and characteristics of the data in memory{p_end}
{p2col:{cmd:'file.dta'}, {cmd:read_dta('file.dta')}}a Stata dataset (formats 113 to 119, Stata 8 and later){p_end}
{p2col:{cmd:'file.parquet'}, {cmd:read_parquet('*.parquet')}}Parquet files; a pattern reads all matching files{p_end}
{p2col:{cmd:'file.csv'}, {cmd:read_csv('file.csv')}}delimited text, with types detected{p_end}
{p2col:{cmd:'file.json'}, {cmd:read_json('file.json')}}JSON, one record per line or an array{p_end}
{p2colreset}{...}

{pstd}
and anything else DuckDB reads, such as the tables of {opt database()}, Excel
files ({cmd:read_xlsx()}) or files on the web and in cloud storage (DuckDB
downloads the extensions it needs). The {browse "https://duckdb.org/docs/stable/sql/introduction":DuckDB documentation}
describes the SQL.


{marker options}{...}
{title:Options}

{dlgtab:Query}

{phang}
{opt query(sql)} gives the SQL. Several statements are separated by
semicolons; they run in order, and the rows of the last one are the result.
Write the SQL within compound double quotes, {cmd:query(`"}...{cmd:"')}, when it
holds double quotes, as quoted names such as {cmd:"foreign"} do. Stata expands
macros in the SQL before {cmd:csql} sees it: write {cmd:\$} for a dollar sign.
In a do-file, {cmd:///} continues the SQL on the next line.

{phang}
{opt file(filename)} reads the SQL from a text file (UTF-8), which may hold
any number of statements and comments and is not subject to macro expansion.

{phang}
{opt args(values)} gives values to the parameters of the statements:
{cmd:$1} or the first {cmd:?} takes the first value, {cmd:$2} or the second
{cmd:?} the second, and so on, in every statement. A value in double quotes
is text, {cmd:.} is {cmd:NULL}, a number is a number, and anything else is
text: {cmd:args(2010 "NY" .)}. Values bound this way need no quoting in the
SQL and cannot change its meaning. Stata expands {cmd:$1} in {opt query()}
as a global macro, so write {cmd:?}, {cmd:\$1}, or use {opt file()}.

{dlgtab:Result}

{marker recovery}{...}
{pstd}
Save a copy of data you need before using {opt clear}, {opt replace} or
{cmd:frame(}{it:name}{cmd:, replace)}. An error can occur after the data
have changed. If you also need the first row in scalars or local macros,
extract it in a separate query before replacing data or overwriting a file.

{phang}
{opt clear} loads the rows of the last statement into memory, replacing the
data there, as {cmd:use, clear} does. Without {opt clear}, {opt frame()},
{opt saving()}, {opt generate} and {opt replace}, {cmd:csql} lists the rows
and leaves the data in memory as they were.

{phang}
{cmd:frame(}{it:name} [{cmd:, replace}]{cmd:)} loads the rows into a new
frame {it:name}. {opt replace} allows the data in an existing frame to be
replaced, including the current frame if you name it. {opt frame()} cannot be
combined with {opt clear}. Requires Stata 16 or later.

{phang}
{opt generate} stores the rows in the data in memory: the last statement
must return a column {cmd:_n}, each row's observation number (select it from
{cmd:stata_n}), and every other column becomes a new variable that holds the
row's value in that observation. Other observations have missing values. A
column named like an existing variable is an error. See
{help csql##store:Storing rows in the data}.

{phang}
{opt replace} stores the rows as {opt generate} does. A column named like an
existing variable replaces its values only in the observations the rows
name. See {help csql##store:Storing rows in the data} for checks and
recovery after an error. With {cmd:csql, install}, {opt replace} installs
DuckDB again.

{phang}
{opt scalar(names)} stores the first row's values in scalars, starting
with the first column. Each requested column must be numeric and among the
first 500. If there are no rows, the scalars are missing.

{phang}
{opt local(names)} stores the values of the first row in local macros of the
caller, as text (numbers with every digit they need), for up to 500 columns.
A zero byte or a value at least {cmd:c(macrolen)} bytes long cannot be
represented in a Stata macro. Such a column is
omitted from automatic {cmd:r()} results and gives error 198 if requested
in {opt local()}. Use {opt clear} to load the full value as {cmd:strL}.

{pmore}
For a nonempty result, {cmd:csql} checks the number of names in
{opt scalar()} and {opt local()} and the types of the columns requested
by {opt scalar()} after loading, saving or storing the rows. For example,
{cmd:SELECT 9 AS x, 'abc' AS y} with {cmd:clear scalar(a b)} returns
error 109 because {cmd:y} is text. The new dataset remains in memory and
scalar {cmd:a} already holds 9. Use {cmd:scalar(a)} for the first column
alone or {cmd:local(a b)} for both values as text.

{phang}
{opt matrix(name)} stores the rows in matrix {it:name}, with the columns'
names; the columns must be numbers, and a matrix holds at most
{cmd:c(max_matdim)} rows and columns. A result without rows is error 2000.

{phang}
{opt explain} runs the last statement under {cmd:EXPLAIN ANALYZE} and lists
its plan, with the rows and time of each step, instead of its rows.

{phang}
{cmd:saving(}{it:filename} [{cmd:,} {it:saveopts}]{cmd:)} saves the rows to
{it:filename}. The extension sets the format: {cmd:.dta} (or none),
{cmd:.parquet} or {cmd:.parq}, {cmd:.csv} or {cmd:.csv.gz} (compressed), and
{cmd:.json}, {cmd:.jsonl} or {cmd:.ndjson}. {opt replace} allows an existing
file to be overwritten. With {opt clear} as well, the saved .dta file is then
loaded. {opt clear}, {opt frame()}, {opt scalar()} and {opt local()} cannot be
combined with the other formats or with {opt partition()}. A .dta or
Parquet file gets the description of the result (see
{help csql##labels:Labels and formats}).

{pmore}
{opt partition(names)} writes a folder, named by {it:filename} without its
extension, of files in Hive's layout, one per combination of values of the
columns {it:names}: {cmd:saving(sales.parquet, partition(year))} writes
{cmd:sales/year=2020/data_0.parquet} and so on. {helpb compress} the data first: a
{cmd:float} {cmd:year} gives {cmd:year=2020.0}. The partition columns are in
the folder names, not in the files; {cmd:read_parquet('sales/*/*.parquet',}
{cmd:hive_partitioning = true)} reads them back. {opt replace} overwrites the files
of the values in the result. {bf:Files of other values from an earlier run stay in}
{bf:the folder}, and a pattern that reads the folder returns them too: delete the
folder first when the set of values can change. Without {opt replace}, the folder
must be new or empty. {opt compression(name)} sets the compression of Parquet, CSV
and JSON files (DuckDB's default otherwise), and {opt rowgroupsize(#)} the
rows per Parquet row group (DuckDB rounds small sizes up to 2,048 rows).

{phang}
{opt rows(#)} sets how many rows to list when the result is neither loaded
nor saved. {cmd:csql} still counts all of them.

{phang}
{opt nolabel} stops {cmd:csql} from carrying variable and value labels from
the data the query read into the result (see
{help csql##labels:Labels and formats}).

{phang}
{opt nodatetime} makes variables with a {cmd:%td}, {cmd:%tc}, {cmd:%tm},
{cmd:%tq}, {cmd:%th} or {cmd:%tw} format read as plain numbers (days,
milliseconds, months, ... since 1960) instead of SQL {cmd:DATE} and
{cmd:TIMESTAMP} values.

{phang}
{opt strl(#)} stores string columns with values longer than {it:#} bytes, from 1
to 2045, as strL. Columns up to 2,045 bytes otherwise become {cmd:str}{it:#}, the
smallest that holds their longest value.

{dlgtab:Engine}

{phang}
{opt database(filename)} opens (or creates) a DuckDB database file and makes
it the default database for this call, so that tables it creates are kept in
the file. The file is attached when the call starts and detached when it
ends, so other programs can use it between calls. Tables made without
{opt database()} last until {cmd:csql, close}.

{phang}
{opt readonly} attaches {opt database()} for reading only, so that other
programs can read it at the same time.

{phang}
{opt memory(limit)} sets how much memory DuckDB may use during this call, for
example {cmd:memory(8GB)} or {cmd:memory(500MB)}. Past it, DuckDB moves data
to {opt tempdir()}. The data in memory in Stata do not count toward the
limit.

{phang}
{opt tempdir(path)} sets where DuckDB writes data that do not fit in memory,
for the rest of the session. The default is a folder in Stata's temporary
folder ({cmd:c(tmpdir)}), which {cmd:csql, close} removes.

{phang}
{opt threads(#)} sets the maximum number of threads for this call.
The default is the {help ctools##threads:ctools setting}.
If any variable in memory is a strL, DuckDB uses one thread for every query, even
one that reads only files. To use more, drop the strL variables, or query from an
empty dataset. strL variables in .dta files and in other frames do not limit the
query.

{pstd}
Text must be valid UTF-8. An invalid string causes an error naming its
variable; it is never silently converted to an empty value. Strings and labels
of {cmd:.dta} files in formats 113 to 117 (Stata 13 and older, and
{helpb saveold}) that are not valid UTF-8 are read as Windows-1252 (Latin-1) and
converted. A damaged {cmd:.dta} file causes error 610. A fractional
{cmd:%td}, {cmd:%tm}, {cmd:%tq}, {cmd:%th} or {cmd:%tw} value, or a date outside the
range of SQL dates, stops the query: {opt nodatetime} reads such variables as
numbers.
For partitioned .dta output, at most 16 partition columns are supported;
uppercase letters and filesystem-sensitive bytes in folder values are
percent-encoded to keep distinct values distinct on Windows.

{phang}
{opt library(filename)} names the DuckDB library to load, for example a
newer release than the one {cmd:csql, install} installs. The global macro
{cmd:CSQL_DUCKDB} does the same for the rest of the session. With
{cmd:csql, install}, {opt library()} is where the library is installed.

{phang}
{opt noprogress} turns off the progress lines: a statement that runs longer
than five seconds shows how far DuckDB has got (or, when DuckDB cannot tell,
how long it has run) every few seconds.

{phang}
{opt verbose} displays a timing breakdown after the results: the plugin's
time setting up DuckDB, running the statements, and fetching, writing or
listing the rows, the time Stata spends around the plugin call (loading the
result with {opt clear} among it), the rows and columns, the DuckDB version,
and the threads.

{phang}
{opt close} ends the session: DuckDB closes, and the tables, views, settings
and attached databases the session holds are gone. The next {cmd:csql} call
starts a new session.

{phang}
{opt install}, {opt replace} and {opt from(location)} are described under
{help csql##install:Installing DuckDB}. {opt version} reports the DuckDB
version and the library file in use.


{marker remarks}{...}
{title:Remarks}

{pstd}
Remarks are presented under the following headings:

{phang2}{help csql##tables:The data in memory and Stata datasets}{p_end}
{phang2}{help csql##session:The session}{p_end}
{phang2}{help csql##store:Storing rows in the data}{p_end}
{phang2}{help csql##frames:Frames}{p_end}
{phang2}{help csql##types:Types}{p_end}
{phang2}{help csql##labels:Labels and formats}{p_end}
{phang2}{help csql##large:Data larger than memory}{p_end}
{phang2}{help csql##functions:Stata functions in SQL}{p_end}
{phang2}{help csql##sql:Writing SQL in Stata}{p_end}

{marker tables}{...}
{title:The data in memory and Stata datasets}

{pstd}
{cmd:stata} has one column per variable, in dataset order, and one row per
observation. {cmd:csql} reads only the variables a query uses and does not
copy the dataset. Numeric missing values ({cmd:.} and {cmd:.a} to {cmd:.z})
read as SQL {cmd:NULL}; strings are never {cmd:NULL}, and {cmd:""} reads as the
empty string, so {cmd:WHERE name = ''} selects observations where {cmd:name}
is empty. A {varlist} gives {cmd:stata} those variables only, in that
order, and {cmd:if} and {cmd:in} its observations: {cmd:csql price mpg if}
{cmd:foreign, query(...)}. In {cmd:stata_n}, {cmd:_n} is still the
observation's number in the data.

{pstd}
If the current dataset exceeds 2,147,483,647 observations before
{cmd:if} or {cmd:in}, {cmd:stata} and {cmd:stata_n} are unavailable.
You can still query files. Writing into that dataset with {opt generate}
or {opt replace}, or reading another frame above the same limit, gives
error 198.

{pstd}
{cmd:stata_vars} lists the variables of the data in memory (position, name,
SQL name, storage type, format, value label, variable label),
{cmd:stata_labels} the value labels in memory (name, value, text), and
{cmd:stata_chars} the characteristics of the dataset ({cmd:_dta}) and of its
variables (owner, name, text), notes among them.

{pstd}
A Stata dataset on disk is read in place, without loading it, and may be
larger than memory: {cmd:SELECT ... FROM 'big.dta'} reads only the columns
the query uses. {cmd:read_dta('file.dta', decode := true)} returns the text of
value labels instead of the values of labeled variables (unlabeled values
become their numbers as text).

{pstd}
A selection or filter without {cmd:ORDER BY} keeps the order of the rows it
reads, as {cmd:keep if} does. Joins and aggregations return rows in an order
of DuckDB's choosing; add {cmd:ORDER BY} when order matters. Queries that do
not need order run faster when they say so, with
{cmd:SET preserve_insertion_order = false;} before them.

{marker session}{...}
{title:The session}

{pstd}
The first {cmd:csql} call of a Stata session opens DuckDB with a database in
memory, and it stays open until {cmd:csql, close}. What one call makes, the
next one finds: tables and views ({cmd:CREATE TEMP TABLE},
{cmd:CREATE VIEW}), settings ({cmd:SET}), variables ({cmd:SET VARIABLE}),
databases attached with {cmd:ATTACH}, extensions loaded, and credentials made
with {cmd:CREATE SECRET}. Calls after the first start in milliseconds.

{pstd}
Template. Supply {cmd:firms.parquet} with an {cmd:industry} column. Start
with an unused table name {cmd:firms}. The last command ends the DuckDB
session and discards all its temporary tables and settings.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("CREATE TEMP TABLE firms AS FROM 'firms.parquet'")}{p_end}
{phang2}{cmd:. csql, query("SELECT industry, count(*) FROM firms GROUP BY ALL")}{p_end}
{phang2}{cmd:. csql, close}{p_end}

{pstd}
{cmd:stata}, {cmd:stata_n} and {cmd:data} always mean the data of the call
that reads them: a view made of {cmd:stata} in one call reads the data in
memory of each later call. This holds beside a table so named in
{opt database()}, the session or an attached database: write that one with its
database, as in {cmd:work.data} ({cmd:memory.data} for one of the session),
also to drop it or to insert into it. A call whose SQL does not use the name
alone leaves it to the table, for views of the database that read it; in other
calls such views read the data of the call, and a note says so. Your own
temporary table or view with one of these names keeps it, also with a note.
Nothing of the data in memory or of a .dta file is
kept between calls (copy them into a table to keep them). Tables kept in the
session hold memory until they are dropped or the session ends; past
{opt memory()}, DuckDB moves them to {opt tempdir()}. If a query fails,
{cmd:csql} rolls back any open DuckDB transaction. This does not undo
{help csql##recovery:changes to Stata data or files}.
{cmd:clear all} does not end the session.

{marker store}{...}
{title:Storing rows in the data}

{pstd}
{opt generate} and {opt replace} store the rows of the last statement in the
data in memory, without loading anything again: each row goes into the
observation its column {cmd:_n} names, and its other columns become variables.
{cmd:stata_n} gives the observation numbers, so the rows may come from window
functions, joins, filters or aggregates, in any order.

{pstd}
Moving average template. Load one observation per {cmd:firm} and {cmd:year}
with numeric {cmd:wage}. The new variable {cmd:ma3} averages wages over the
current and up to two preceding observations within each firm.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT _n, avg(wage) OVER (PARTITION BY firm ORDER BY year ROWS 2 PRECEDING) AS ma3 FROM stata_n") generate}{p_end}

{pstd}
Price template. Load {cmd:ticker} and {cmd:date}. Supply
{cmd:prices.parquet} with one {cmd:price} per {cmd:ticker} and {cmd:date}.
For each ticker, the new variable {cmd:price} takes the price from the
latest record on or before the observation date.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT s._n, p.price FROM stata_n s ASOF JOIN 'prices.parquet' p ON s.ticker = p.ticker AND s.date >= p.date") generate}{p_end}

{pstd}
{cmd:_n} must be a whole number from 1 to {cmd:_N} in every row, and no
observation may take two rows. {cmd:csql} checks both conditions before
writing any values. If a check fails, the data in memory remain unchanged.

{pstd}
If a storage error occurs after {opt replace} has begun to change variable
types or write values, {cmd:csql} drops newly created variables. Existing
variables may retain a new storage type or some of the new values. A later
error in {help csql##recovery:extracting the first row} leaves the completed
write in place, including any new variables.

{pstd}
Observations absent from the result have missing values in new variables
and keep their values in replaced ones. A {cmd:NULL} stores missing
({cmd:.} or {cmd:""}). SQL has a single {cmd:NULL}, so extended missing values do not
survive a round trip: {opt replace} with a query that returns {cmd:x}
unchanged turns {cmd:.a} to {cmd:.z} in {cmd:x} into {cmd:.}.

{pstd}
New variables take the types, formats and labels a load with {opt clear}
would give them (see {help csql##types:Types}). A replaced variable keeps its
format and labels, and its storage type is promoted, never demoted, to hold
the new values: a {cmd:byte} becomes an {cmd:int} or {cmd:long}, a
{cmd:str5} a {cmd:str12}, a {cmd:float} a {cmd:double}. A value label from a
source whose name is already used in memory by a label with other contents is
renamed ({it:name}{cmd:_1}, ...). The data stay sorted unless a replaced
variable is one of the sort variables. Break waits until the store is done.

{marker frames}{...}
{title:Frames}

{pstd}
In Stata 16 and later, {cmd:frames.}{it:name} reads frame {it:name}, so a
query can join the data in memory with other frames.

{pstd}
Template. The current frame must contain {cmd:firm_id} and a second
frame named {cmd:firms} must contain {cmd:firm_id} and {cmd:industry}.
The query creates a new frame named {cmd:merged}.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT s.*, f.industry FROM stata s JOIN frames.firms f USING (firm_id)") frame(merged)}{p_end}

{pstd}
Frames other than the current one are copied into DuckDB for the call (the
plugin interface reads only the current frame) and dropped when it ends;
{cmd:frames.}{it:current} is the data in memory itself. Results take labels
from the frames read as from other sources. Use a new name in {opt frame()}
to keep the current data and all other frames intact.

{marker types}{...}
{title:Types}

{pstd}
Stata's storage types read as {cmd:TINYINT} (byte), {cmd:SMALLINT} (int),
{cmd:INTEGER} (long), {cmd:FLOAT} (float), {cmd:DOUBLE} (double) and
{cmd:VARCHAR} (str{it:#} and strL). Variables with a {cmd:%td} format read as
{cmd:DATE} and with a {cmd:%tc} format as {cmd:TIMESTAMP}, unless
{opt nodatetime}. Variables with a {cmd:%tm}, {cmd:%tq}, {cmd:%th} or
{cmd:%tw} format read as the {cmd:DATE} their month, quarter, half-year or
week starts on, so that {cmd:month(m)} or {cmd:m + INTERVAL 1 MONTH} work, and
a {cmd:DATE} column named like such a variable comes back as that period with
its format. Other {cmd:%t} formats ({cmd:%ty}, {cmd:%tb}) read as numbers.

{pstd}
Results are stored in the narrowest Stata type that holds every value, as
{helpb compress} would: integers as {cmd:byte}, {cmd:int} or {cmd:long} by
their range, else {cmd:double}; {cmd:BOOLEAN} as {cmd:byte} (0 or 1);
{cmd:FLOAT} as {cmd:float}; {cmd:DOUBLE} and {cmd:DECIMAL} as {cmd:double};
{cmd:DATE} as {cmd:long} with format {cmd:%td}; {cmd:TIMESTAMP} (any precision;
with time zone, in UTC) as {cmd:double} with format {cmd:%tc}; {cmd:TIME} as
{cmd:double} with format {cmd:%tcHH:MM:SS}; {cmd:VARCHAR} as {cmd:str}{it:#} or
strL; {cmd:BLOB} as a binary strL; and {cmd:ENUM} as integer codes 1, 2, ...
with a value label that holds its values. Other types (lists, structs, maps,
intervals, UUIDs) are converted to text. {cmd:NULL} becomes missing ({cmd:.})
or {cmd:""}.

{pstd}
Stata cannot hold every SQL value. Integers beyond 2^53 lose precision in a
{cmd:double}, and NaN, infinities, doubles beyond {cmd:c(maxdouble)} and
{cmd:FLOAT} values beyond {cmd:c(maxfloat)} become missing; {cmd:csql} reports how many values were affected. Column names that
are not valid Stata names are changed (for example {cmd:count_star()} becomes
{cmd:count_star__}), and the variable label then holds the original name.

{marker labels}{...}
{title:Labels and formats}

{pstd}
A result column with the name of a variable the query read, from the data in
memory or a Stata dataset, takes that variable's variable label and display
format and, when it holds integers, its value label. When several sources
have the variable, the first one the query reads provides them. Labels do not
follow renaming ({cmd:price AS p}), and an aggregate named like a source
variable ({cmd:SUM(sales) AS sales}) keeps that variable's label. Specify
{opt nolabel} to carry no labels.

{pstd}
An {cmd:ENUM} column's value label has the column's name. When two value
labels would share a name (an {cmd:ENUM} named like an inherited label, or
labels of the same name but different contents from two sources), the
inherited label, or the one from the first column that uses it, keeps the
name and the other is named {it:name}{cmd:_1} (then {it:name}{cmd:_2}, ...),
a name no other label has. Same-named labels with the same contents are
written once.

{pstd}
The result takes the data label, notes and characteristics of the dataset
({cmd:_dta}) from the first source the query read, and each variable's notes
and characteristics from the source variable it takes its label from;
{opt nolabel} carries none of them. Its characteristic {cmd:_dta[csql_query]}
holds the last statement (the one whose rows the result has; earlier
statements, which may create secrets or attach databases with passwords, are
not kept), and {cmd:_dta[csql_duckdb]} the DuckDB version.

{pstd}
Parquet files {cmd:csql} writes carry this description in their metadata,
in the format {browse "https://github.com/reisportela/parqit":parqit} uses
(keys {cmd:parqit.schema}, {cmd:parqit.vallabs}, {cmd:parqit.chars} and
{cmd:parqit.dtalabel}), and a query that reads Parquet files named in its
SQL (or a Parquet {cmd:using} file) takes labels, notes and characteristics
from those keys, as from a .dta file. So Parquet files written by either
{cmd:csql} or {cmd:parqit} keep their Stata labels for both. For a pattern of
files, the first file's metadata speak for all; files on the web or in cloud
storage are not read for it.

{marker large}{...}
{title:Data larger than memory}

{pstd}
DuckDB streams through files and keeps only what a query needs in memory.
Filters, column selection and aggregations over Parquet files read only the
parts of the files they need. Hash tables for joins and aggregations, and
sorts, move to {opt tempdir()} when they outgrow {opt memory()}. Save large
results as Parquet with {opt saving()}; they need not fit in memory. Results
loaded with {opt clear} or saved as .dta must fit, as must the data in
memory.

{pstd}
A folder of Parquet files written by year, say, is read as one table with
{cmd:read_parquet('sales/*/*.parquet', hive_partitioning := true)}, and a
filter on the partition column skips the other folders.

{marker functions}{...}
{title:Stata functions in SQL}

{pstd}
Stata's date and distribution functions are SQL functions too, with Stata's
arguments and Stata's missing values ({cmd:NULL}):

{p2colset 9 36 38 2}{...}
{p2col:{cmd:mdy(}{it:m}{cmd:,}{it:d}{cmd:,}{it:y}{cmd:)}}a {cmd:DATE}; {cmd:NULL} for a day that does not exist{p_end}
{p2col:{cmd:ym()}, {cmd:yq()}, {cmd:yh()}, {cmd:yw()}}month, quarter, half-year and week numbers ({cmd:%tm}, ...){p_end}
{p2col:{cmd:dofm()}, {cmd:dofq()}, {cmd:dofh()}, {cmd:dofw()}}the {cmd:DATE} a period starts on{p_end}
{p2col:{cmd:mofd()}, {cmd:qofd()}, {cmd:hofd()}, {cmd:wofd()}}the period of a {cmd:DATE} (or of a Stata day number){p_end}
{p2col:{cmd:normal()}, {cmd:normalden()}, {cmd:invnormal()}}the standard normal{p_end}
{p2col:{cmd:ttail()}, {cmd:invttail()}}Student's t{p_end}
{p2col:{cmd:chi2()}, {cmd:chi2tail()}, {cmd:invchi2()}, {cmd:invchi2tail()}}chi-squared{p_end}
{p2col:{cmd:F()}, {cmd:Ftail()}, {cmd:invF()}, {cmd:invFtail()}}F{p_end}
{p2colreset}{...}

{pstd}
Weeks follow Stata: week 1 starts on 1 January and week 52 ends on 31
December. The dates are exact. The distribution functions are computed by
csql, not by Stata, and agree with Stata's to about 13 significant digits or
better (the tests check 1e-12).

{marker sql}{...}
{title:Writing SQL in Stata}

{pstd}
Names that are SQL keywords, such as {cmd:foreign}, {cmd:year} in some
contexts, or {cmd:order}, must be quoted, {cmd:"foreign"}, and the SQL then
goes within compound quotes. This example assumes {cmd:foreign} and
numeric {cmd:price} are in memory, as in {cmd:sysuse auto}.

{* template}{...}
{phang2}{cmd:. csql, query(`"SELECT "foreign", avg(price) FROM stata GROUP BY "foreign""')}{p_end}

{pstd}
Strings in SQL take single quotes ({cmd:'cat3'}), as do file names. Long
queries read best from a file with {opt file()}.


{marker install}{...}
{title:Installing DuckDB}

{pstd}
{cmd:csql} uses the official DuckDB library, which is not part of the ctools
package because of its size. {cmd:csql, install} downloads DuckDB
{cmd:2.0.1} for your computer from
{browse "https://github.com/duckdb/duckdb/releases/tag/v2.0.1":github.com/duckdb/duckdb}
(about 20 MB), checks it against the SHA-256 checksum pinned in {cmd:csql.ado},
and saves the library in your PLUS folder ({cmd:c(sysdir_plus)}, subfolder
{cmd:d}). It is needed once per computer. {opt replace} installs it again.

{pstd}
On a computer without internet access, download
{cmd:duckdb-shared-libs-windows-amd64.tar.gz},
{cmd:duckdb-shared-libs-osx-arm64.tar.gz} (Apple Silicon),
{cmd:duckdb-shared-libs-osx-amd64.tar.gz} (Intel Mac) or
{cmd:duckdb-shared-libs-linux-amd64.tar.gz} from that page elsewhere, copy it
over, and type {cmd:csql, install from(}{it:folder or file}{cmd:)}. A library file
({cmd:duckdb.dll}, {cmd:libduckdb.dylib} or {cmd:libduckdb.so}) given to
{opt from()} is copied as it is, without a checksum.

{pstd}
Another DuckDB release (1.1 or later) can be used with {opt library()} or
{cmd:global CSQL_DUCKDB}; {cmd:csql} is tested with 2.0.1. DuckDB's Linux
library needs glibc 2.25 or later and the C++ runtime of GCC 6 or later
(RHEL 8, Ubuntu 18.04 and newer; not CentOS 7, which ctools otherwise
supports). Its macOS library needs macOS 11 or later.


{marker examples}{...}
{title:Examples}

{pstd}These examples require the DuckDB library. See
{help csql##install:Installing DuckDB} for the one-time setup.{p_end}

{pstd}{ul:Examples using the auto data}{p_end}

{pstd}Save any data you want to keep. Run this sequence in a fresh Stata
session in an empty working directory. It replaces the data in memory,
sets scalars {cmd:n} and {cmd:mean} and matrix {cmd:M}, and writes files
as described below. The final command ends the DuckDB session.{p_end}

{pstd}List the most expensive cars{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. csql, query("SELECT make, price, mpg FROM stata ORDER BY price DESC LIMIT 5")}{p_end}

{pstd}Load means by group into memory. {cmd:foreign} keeps its labels.{p_end}
{phang2}{cmd:. csql, query(`"SELECT "foreign", count(*) AS n, avg(price) AS price FROM stata GROUP BY ALL"') clear}{p_end}

{pstd}Reload the car observations and keep a temporary table in the session.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. csql, query("CREATE TEMP TABLE cars AS SELECT * FROM stata")}{p_end}
{phang2}{cmd:. csql, query("SELECT count(*) FROM cars")}{p_end}

{pstd}Within each origin, calculate each car's price rank and the
difference between its price and the group mean.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. csql, query(`"SELECT _n, rank() OVER w AS rank, price - avg(price) OVER (PARTITION BY "foreign") AS dprice FROM stata_n WINDOW w AS (PARTITION BY "foreign" ORDER BY price)"') generate}{p_end}

{pstd}Replace a variable in some observations only{p_end}
{phang2}{cmd:. csql, query("SELECT _n, price * 1.1 AS price FROM stata_n WHERE rep78 = 5") replace}{p_end}

{pstd}In Stata 16 or later, join another frame and load the result into
a third. Run this block together so the temporary names remain available.{p_end}
{phang2}{cmd:. tempname origins regions}{p_end}
{phang2}{cmd:. frame create `origins'}{p_end}
{phang2}{cmd:. frame `origins': set obs 2}{p_end}
{phang2}{cmd:. frame `origins': generate byte foreign = _n - 1}{p_end}
{phang2}{cmd:. frame `origins': generate str8 region = cond(foreign, "abroad", "home")}{p_end}
{phang2}{cmd:. csql, query(`"SELECT s.make, o.region FROM stata s JOIN frames.`origins' o USING ("foreign")"') frame(`regions')}{p_end}
{phang2}{cmd:. frame `regions': list in 1/5}{p_end}
{phang2}{cmd:. frame drop `origins'}{p_end}
{phang2}{cmd:. frame drop `regions'}{p_end}

{pstd}Store the count and mean for foreign cars in scalars.{p_end}
{phang2}{cmd:. sysuse auto, clear}{p_end}
{phang2}{cmd:. csql price mpg if foreign, query("SELECT count(*), avg(price) FROM stata") scalar(n mean)}{p_end}

{pstd}A one-row result leaves its columns in r(){p_end}
{phang2}{cmd:. csql, query("SELECT max(price) AS top FROM stata")}{p_end}
{phang2}{cmd:. display r(top)}{p_end}

{pstd}Means by group into a matrix{p_end}
{phang2}{cmd:. csql, query(`"SELECT "foreign", avg(price) AS price, avg(mpg) AS mpg FROM stata GROUP BY ALL ORDER BY 1"') matrix(M)}{p_end}

{pstd}Values bound to parameters{p_end}
{phang2}{cmd:. csql, query("SELECT make, price FROM stata WHERE price > ? AND make LIKE ?") args(10000 "C%")}{p_end}

{pstd}Write one .dta file per repair rating in {cmd:byrep/} and a Parquet
file with Snappy compression. Both commands overwrite existing output.{p_end}
{phang2}{cmd:. csql, query("SELECT * FROM stata") saving(byrep.dta, partition(rep78) replace)}{p_end}
{phang2}{cmd:. csql, query("SELECT * FROM stata") saving(auto.parquet, replace compression(snappy))}{p_end}

{pstd}Use {cmd:COPY} to write or overwrite {cmd:prices.dta} inside a script.{p_end}
{phang2}{cmd:. csql, query("COPY (SELECT make, price FROM stata) TO 'prices.dta'; SELECT count(*) FROM 'prices.dta'")}{p_end}

{pstd}Use Stata functions in SQL and inspect a query plan.{p_end}
{phang2}{cmd:. csql, query("SELECT ttail(20, 2.1) AS p, mofd(mdy(3, 15, 2024)) AS m")}{p_end}
{phang2}{cmd:. csql, query("SELECT rep78, avg(price) FROM stata GROUP BY ALL") explain}{p_end}

{pstd}End the session{p_end}
{phang2}{cmd:. csql, close}{p_end}

{pstd}{ul:Templates for your own files}{p_end}

{pstd}These templates are independent. Supply the listed inputs for each.
Commands with {opt clear} replace the data in memory.{p_end}

{pstd}Aggregate {cmd:transactions.parquet} with columns {cmd:firm_id},
{cmd:year} and numeric {cmd:sales}.{p_end}
{* template}{...}
{phang2}{cmd:. csql using "transactions.parquet", query("SELECT firm_id, year, SUM(sales) AS sales FROM data GROUP BY firm_id, year") clear}{p_end}

{pstd}Join {cmd:sales.parquet} to {cmd:firms.parquet}. Both need
{cmd:firm_id}, and the latter must also contain {cmd:industry}.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT a.*, b.industry FROM read_parquet('sales.parquet') a JOIN read_parquet('firms.parquet') b ON a.firm_id = b.firm_id") clear}{p_end}

{pstd}Load data with {cmd:firm_id} into memory and join them to
{cmd:firms.dta} on disk, which must contain {cmd:firm_id} and {cmd:industry}.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT s.*, f.industry FROM stata s LEFT JOIN 'firms.dta' f USING (firm_id)") clear}{p_end}

{pstd}Read a subset of {cmd:big.dta} with variables {cmd:id},
numeric {cmd:year} and {cmd:income}.{p_end}
{* template}{...}
{phang2}{cmd:. csql using "big.dta", query("SELECT id, year, income FROM data WHERE year >= 2010") clear}{p_end}

{pstd}Combine CSV files with the same columns in {cmd:raw/}. This
overwrites {cmd:all.parquet} if it exists.{p_end}
{* template}{...}
{phang2}{cmd:. csql, query("SELECT * FROM read_csv('raw/*.csv')") saving("all.parquet", replace)}{p_end}

{pstd}Supply {cmd:firms.dta} with an {cmd:industry} variable.
The first command creates or replaces the persistent table {cmd:firms}
in {cmd:work.duckdb}. The second reads that table.{p_end}
{* template}{...}
{phang2}{cmd:. csql, database("work.duckdb") query("CREATE OR REPLACE TABLE firms AS SELECT * FROM 'firms.dta'")}{p_end}
{phang2}{cmd:. csql, database("work.duckdb") query("SELECT industry, count(*) FROM firms GROUP BY ALL")}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:csql} stores the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{p2col 5 20 24 2: Scalars}{p_end}
{synopt:{cmd:r(N)}}rows of the last statement (listed, loaded, saved or stored){p_end}
{synopt:{cmd:r(k)}}columns of the last statement ({opt generate} and {opt replace}: those stored, without {cmd:_n}){p_end}
{synopt:{cmd:r(changed)}}rows changed, when the last statement changes a table{p_end}
{synopt:{cmd:r(session)}}{cmd:csql, version}: 1 when a session is open{p_end}
{synopt:{cmd:r(}{it:column}{cmd:)}}a result of one row that is listed, loaded, stored or saved in one .dta file: the value of each of the first 500 columns, a scalar for a number and a macro for text (not for columns named like csql's own results){p_end}

{p2col 5 20 24 2: Macros}{p_end}
{synopt:{cmd:r(version)}}the DuckDB version{p_end}
{synopt:{cmd:r(library)}}the DuckDB library file{p_end}
{synopt:{cmd:r(saving)}}the file saved by {opt saving()}{p_end}
{synopt:{cmd:r(frame)}}the frame loaded by {opt frame()}{p_end}
{synopt:{cmd:r(renamed)}}variables whose names were changed to valid Stata names{p_end}
{p2colreset}{...}


{title:Author}

{pstd}
Michael Droste{break}
{browse "https://github.com/mdroste/stata-ctools":github.com/mdroste/stata-ctools}


{* ctools-attribution:begin (generated by scripts/sync_attribution.py; edit config/attribution.json)}{...}
{marker acknowledgments}{...}
{title:Acknowledgments}

{pstd}
{cmd:csql} is a ctools command, not a reimplementation of a Stata command. Its
queries run in {browse "https://duckdb.org":DuckDB}, developed by Mark
Raasveldt, Hannes Mühleisen, and the DuckDB contributors, and released by the
DuckDB Foundation under the MIT license.

{pstd}
{cmd:csql} is tested with this version of DuckDB:

{p2colset 9 27 29 2}{...}
{p2col:Software}DuckDB{p_end}
{p2col:Authors}Mark Raasveldt, Hannes Mühleisen, and the DuckDB
contributors{p_end}
{p2col:Version}2.0.1{p_end}
{p2col:Source}{browse "https://github.com/duckdb/duckdb/releases/tag/v2.0.1":GitHub (duckdb/duckdb)}{p_end}
{p2col:License}MIT, Stichting DuckDB Foundation{p_end}
{p2colreset}{...}

{pstd}
ctools ships DuckDB's C API header ({cmd:duckdb.h}). The library itself is not
part of ctools: {cmd:csql, install} downloads it from DuckDB's own releases,
and {cmd:library()} loads another DuckDB release (1.1 or later).
{help ctools##licenses:help ctools##licenses} reproduces the DuckDB license.

{pstd}
{browse "https://github.com/reisportela/parqit":parqit}, by Miguel Portela,
Rute Costa, Paulo Guimarães, and Marta Silva, also runs DuckDB inside Stata
and does much of what {cmd:csql} does: it filters, joins, aggregates, and
reshapes Parquet and other files larger than memory and loads the result into
Stata. Its commands follow Stata's ({cmd:keep}, {cmd:generate},
{cmd:collapse}, {cmd:merge}) rather than SQL, and it keeps Stata labels and
formats in the Parquet files it writes. {cmd:csql} is not a reimplementation
of {cmd:parqit} and is not tested against it.

{pstd}
If you use {cmd:csql} in published work, please cite DuckDB:

{phang2}Raasveldt, M., and H. Mühleisen. 2019. DuckDB: An embeddable
analytical database. In
{it:Proceedings of the 2019 International Conference on Management of Data (SIGMOD '19)},
1981-1984. New York: ACM.
{browse "https://doi.org/10.1145/3299869.3320212":https://doi.org/10.1145/3299869.3320212}.{p_end}

{pstd}
Please report bugs and questions about {cmd:csql} at
{browse "https://github.com/mdroste/stata-ctools/issues":github.com/mdroste/stata-ctools/issues}.
{* ctools-attribution:end}{...}


{title:Also see}

{pstd}{help use}, {help collapse}, {help joinby}, {help cimport}, {help cexport}, {help ctools}

{pstd}{browse "https://github.com/reisportela/parqit":parqit} (Portela, Costa, Guimarães, and Silva), which also runs DuckDB inside Stata, through Stata-style commands{p_end}
