swtch <- function(x,i,j) {x[c(i,j)] <- x[c(j,i)]; x}
swtch = compiler::cmpfun(swtch)
