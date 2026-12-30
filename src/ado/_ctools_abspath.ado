*! version 1.7.2 20261230 github.com/mdroste/stata-ctools
*! Normalize a local file path lexically, including relative dot components.
program define _ctools_abspath
    version 14.1
    args result filename
    mata: st_local("filename", _ctools_abspath(pwd(),st_local("filename")))
    c_local `result' `"`macval(filename)'"'
end

capture mata: mata drop _ctools_abspath()
mata:
/* An absolute path from the working directory and a relative path, made as
   Stata 16's path resolution makes it (which Stata 14.1 lacks): forward
   slashes, no empty, . or .. components, no trailing slash. */
string scalar _ctools_abspath(string scalar base, string scalar f)
{
    string scalar s, prefix, part
    string rowvector stack
    real scalar at
    s = subinstr(pathisabs(f) ? f : base + "/" + f, "\", "/", .)
    prefix = ""
    if (substr(s, 1, 2) == "//") prefix = "//"
    else if (substr(s, 1, 1) == "/") prefix = "/"
    else if (regexm(s, "^[A-Za-z]:")) {
        prefix = substr(s, 1, 2) + "/"
        s = substr(s, 3, .)
    }
    stack = J(1, 0, "")
    while (s != "") {
        at = strpos(s, "/")
        if (at) {
            part = substr(s, 1, at - 1)
            s = substr(s, at + 1, .)
        }
        else {
            part = s
            s = ""
        }
        if (part == "" | part == ".") continue
        if (part == "..") {
            if (cols(stack)) stack = cols(stack) > 1 ? stack[1..cols(stack) - 1] : J(1, 0, "")
            continue
        }
        stack = (stack, part)
    }
    return(prefix + invtokens(stack, "/"))
}
end
