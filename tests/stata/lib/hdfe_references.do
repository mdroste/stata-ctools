* hdfe_references.do: reference computations shared by the HDFE estimator
* cases. Load with do, after validate_setup.do.
*
* _conley_ref(e, X, lat, lon, t, p, cut, bart, lag, acreg, ld, hac): the
* vce(conley) sandwich D*M*D, D = invsym(X'X), with the meat summed by brute
* force over every pair of rows, in ols_spatial_HAC's convention (acreg 0)
* or acreg's (acreg 1, whose V keeps the lower triangle in e(b)'s order).
* cut is the distance cutoff in km, bart 1 for the Bartlett kernel in
* distance, lag the time cutoff, ld acreg's lag cutoff across units and hac
* 1 for its Bartlett weights in time. Checked against ols_spatial_HAC 3 and
* acreg (December 2020) when it was written (within 2e-13 and 1e-12, and
* 1e-14 for acreg 2SLS).
capture mata mata drop _conley_ref()
mata:
real matrix _conley_ref(real colvector e, real matrix X, real colvector lat,
    real colvector lon, real colvector t, real colvector p, real scalar cut,
    real scalar bart, real scalar lag, real scalar acreg, real scalar ld,
    real scalar hac)
{
    real scalar N, K, i, j, w, d, gap, ls, ola, olo
    real matrix M, D, V
    real rowvector g
    real colvector olat, olon, first
    N = rows(X)
    K = cols(X)
    // acreg: every unit at its first observation in (panel, time) order
    olat = lat
    olon = lon
    if (acreg) {
        for (i = 1; i <= N; i++) {
            first = selectindex(p :== p[i])
            first = first[order(t[first], 1)]
            olat[i] = lat[first[1]]
            olon[i] = lon[first[1]]
        }
    }
    M = J(K, K, 0)
    for (i = 1; i <= N; i++) {
        g = J(1, K, 0)
        ola = olat[i]
        olo = olon[i]
        ls = cos(ola * pi() / 180) * 111
        for (j = 1; j <= N; j++) {
            w = 0
            gap = abs(t[i] - t[j])
            if (!acreg) {
                if (t[i] == t[j]) {
                    d = sqrt((111 * (lat[i] - lat[j]))^2 + (cos(lat[i] * pi() / 180) * 111 * (lon[i] - lon[j]))^2)
                    if (d <= cut) w = bart ? 1 - d / cut : 1
                }
                else if (p[i] == p[j] & gap <= lag) w = 1 - gap / (lag + 1)
            }
            else if (p[i] == p[j]) {
                if (lag > 0) {
                    if (gap <= lag) w = hac ? 1 - gap / (lag + 1) : 1
                }
                else w = (t[i] == t[j])
            }
            else if (gap <= ld) {
                d = sqrt((111 * (ola - lat[j]))^2 + (ls * (olo - lon[j]))^2)
                if (d <= cut) {
                    w = hac ? 1 - gap / (ld + 1) : 1
                    if (bart) w = w * (1 - abs(d / cut))
                }
            }
            if (w != 0) g = g + w * e[j] * X[j, .]
        }
        M = M + (X[i, .]' * e[i]) * g
    }
    D = invsym(cross(X, X))
    V = D * M * D
    if (acreg) {
        V = V'
        _makesymmetric(V)
    }
    else V = (V + V') / 2
    return(V)
}
end
