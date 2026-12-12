insheet using _p7.csv

label variable x_by1 "x; g==a"
label variable x_by2 "x; g==b"
label variable y_by1 "y; g==a"
label variable y_by2 "y; g==b"

twoway (scatter y_by1 x_by1, mcolor(navy) lcolor(navy)) (scatter y_by2 x_by2, mcolor(maroon) lcolor(maroon)) , graphregion(fcolor(white))  xtitle(x) ytitle(y) legend(lab(1 g=a) lab(2 g=b) order(1 2)) nodraw
