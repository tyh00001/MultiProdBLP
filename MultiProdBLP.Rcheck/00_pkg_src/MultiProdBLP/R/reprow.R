rep.row = function(x,n){
  matrix(x, nrow=n, ncol = length(x),byrow = T)
}
