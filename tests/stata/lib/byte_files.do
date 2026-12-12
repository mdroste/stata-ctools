* byte_files.do: Mata helpers that read, write and compare whole files as bytes.
* Kept out of validate_setup.do: set maxvar refuses to run while Mata holds
* functions, so only the cases that use these load them.
/* Whole files as bytes: cio_read_file(path); cio_write_file(path, text)
   replaces any file at path; cio_same_file(a, b) is 1 when both hold the
   same bytes, and otherwise shows where they first differ;
   cio_first_difference(a, b) is "" for the same bytes, and otherwise says
   where they first differ, with the bytes around it (CR, LF, tab and other
   control bytes written as <13> and so on). */
capture mata: mata drop cio_read_file()
capture mata: mata drop cio_first_difference()
capture mata: mata drop cio_shown_bytes()
capture mata: mata drop cio_write_file()
capture mata: mata drop cio_same_file()
mata:
string scalar cio_read_file(string scalar path)
{
    real scalar fh
    string scalar s, chunk
    fh = fopen(path, "r")
    s = ""
    while ((chunk = fread(fh, 1048576)) != J(0, 0, "")) s = s + chunk
    fclose(fh)
    return(s)
}
void cio_write_file(string scalar path, string scalar text)
{
    real scalar fh
    if (fileexists(path)) unlink(path)
    fh = fopen(path, "w")
    fwrite(fh, text)
    fclose(fh)
}
string scalar cio_shown_bytes(string scalar s)
{
    real scalar i, c
    string scalar out
    out = ""
    for (i = 1; i <= strlen(s); i++) {
        c = ascii(substr(s, i, 1))
        out = out + ((c < 32 | c == 34 | c == 96 | c == 39 | c == 36) ? "<" + strofreal(c) + ">" : substr(s, i, 1))
    }
    return(out)
}
string scalar cio_first_difference(string scalar a, string scalar b)
{
    real scalar i
    string scalar x, y
    x = cio_read_file(a)
    y = cio_read_file(b)
    if (x == y) return("")
    for (i = 1; i <= min((strlen(x), strlen(y))); i++) if (substr(x, i, 1) != substr(y, i, 1)) break
    return("first difference at byte " + strofreal(i) + " of " + strofreal(strlen(x)) + " and " + strofreal(strlen(y)) + ": [" + cio_shown_bytes(substr(x, max((1, i - 20)), 50)) + "] vs [" + cio_shown_bytes(substr(y, max((1, i - 20)), 50)) + "]")
}
real scalar cio_same_file(string scalar a, string scalar b)
{
    real scalar i
    string scalar x, y
    x = cio_read_file(a)
    y = cio_read_file(b)
    if (x == y) return(1)
    for (i = 1; i <= min((strlen(x), strlen(y))); i++) if (substr(x, i, 1) != substr(y, i, 1)) break
    printf("%s and %s differ at byte %g:\n%s\n%s\n", a, b, i, substr(x, max((1, i - 30)), 80), substr(y, max((1, i - 30)), 80))
    return(0)
}
end
