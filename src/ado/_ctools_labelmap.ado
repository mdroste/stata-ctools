*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
* cencode (__ce) and cdecode (__cd) share the same byte-counted label map.
* Only decode can use extended missing codes and truncate label text.
* Hand back literal bytes by copying the local, or use the caller's tempfile
* when the map exceeds Stata's macro limit. A zero ok flag requests Stata.
program define _ctools_labelmap
    version 14.1
    args prefix label maxlength path
    mata: _ctools_labelmap_pack(st_local("label"), st_local("prefix") == "__ce", ///
        `maxlength', st_local("path"))
    c_local `prefix'_ok `ok'
    if `ok' {
        if "`mapflag'" == "" c_local `prefix'_map : copy local map
        else c_local `prefix'_map ""
        c_local `prefix'_mapflag `mapflag'
        c_local `prefix'_len `len'
        c_local `prefix'_width `width'
    }
end

capture mata: mata drop _ctools_labelmap_pack()
capture mata: mata drop _ctools_labelmap_write()
mata:
/* Write text to the file path, replacing any file there; 1 on success. */
real scalar _ctools_labelmap_write(string scalar path, string scalar text)
{
    real scalar fh

    if (fileexists(path)) unlink(path)
    fh = _fopen(path, "w")
    if (fh < 0) return(0)
    if (_fwrite(fh, text) < 0) {
        (void) _fclose(fh)
        return(0)
    }
    return(_fclose(fh) == 0)
}

void _ctools_labelmap_pack(string scalar label, real scalar encode, real scalar maxlength,
                            string scalar path)
{
    real colvector values, lengths
    string colvector text, entries, separators
    string scalar header, packed
    real scalar i, width, pos

    st_local("ok", "0")
    st_local("mapflag", "")
    if (!st_vlexists(label)) return
    st_vlload(label, values, text)
    if (!rows(values)) {
        /* An empty existing label may be extended with strings from the data. */
        if (encode) {
            st_local("map", "0 |")
            st_local("len", "3")
            st_local("ok", "1")
        }
        return
    }
    if (encode) {
        if (rows(values) > 65536 | missing(values) | any(values :!= floor(values))) return
    }
    lengths = strlen(text)
    /* Like decode, the new variable is as wide as the longest label text. */
    width = max((1 \ lengths))
    if (maxlength > 0 & maxlength < width) {
        for (i = 1; i <= rows(text); i++) {
            if (lengths[i] > maxlength) {
                if (max(ascii(text[i])) > 127) return
                text[i] = substr(text[i], 1, maxlength)
                lengths[i] = maxlength
            }
        }
        width = maxlength
    }
    if (width > 2045) return

    /* Format each possible byte length once when there are fewer lengths
       than labels. %16.0g prints every signed 32-bit code in full. */
    if (width < rows(values)) {
        separators = " " :+ strofreal(0::width) :+ " "
        separators = separators[lengths :+ 1]
    }
    else separators = " " :+ strofreal(lengths) :+ " "
    entries = strofreal(values, "%16.0g") :+ separators :+ text

    /* Leave a space between entries and write the bytes in place, without
       transposing the strings or appending a separator to every copy. */
    header = strofreal(rows(values)) + " "
    lengths = strlen(entries) :+ 1
    packed = header + sum(lengths)*" " + "|"
    pos = strlen(header) + 1
    for (i = 1; i <= rows(entries); i++) {
        _substr(packed, entries[i], pos)
        pos = pos + lengths[i]
    }
    if (pos != strlen(packed)) return
    if (strlen(packed) < c("macrolen")) st_local("map", packed)
    else {
        if (!_ctools_labelmap_write(path, packed)) return
        st_local("mapflag", "mapfile")
    }
    st_local("len", strofreal(strlen(packed), "%21.0f"))
    st_local("width", strofreal(width))
    st_local("ok", "1")
}
end
