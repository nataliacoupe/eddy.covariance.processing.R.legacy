matread <- function(fname){	
  
  mm <- NULL
        xx <- scan(fname, n = 2., quiet=T)

        if(length(xx)==2) {  # will be length=0 if file empty
	         colnames <- scan(fname, what = character(), n = xx[2.],
                             skip = 1., multi.line = T, quiet=T)

            mscan = scan(fname, what = "", skip = xx[1.], quiet=T)
            mscan[substring(mscan,1,1)=="*"] = NA

            mm <- matrix(as.numeric(mscan),  ncol = xx[2.], byrow = T)
            dimnames(mm) <- list(NULL, colnames)
            #print(fname)
	}
        mm
}
