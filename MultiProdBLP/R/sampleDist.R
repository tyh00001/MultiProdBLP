sampleDist = function(n, group, prob, msg = TRUE) {

#Adapted from Andres's codes.
  # This version should possibly avoid getting zero for certain goods.
  cdf_I = cumsum(rep(1/n,n))
  cdf_S = cumsum(prob)

  c = rep(0,n)

  for(l in 1:group){
    if (l == 1) c[which(cdf_I<=cdf_S[l])] = l
    else if (l==group) c[which(cdf_S[l-1]<cdf_I)] = l
    else c[which(cdf_S[l-1]<cdf_I & cdf_I<=cdf_S[l])] = l
  }

#   tmp = round(prob*n)
#  # if (sum(tmp[-1])<n) . = c(n - sum(tmp[-1]),tmp[-1])
#  # else . = tmp
# #  sample(rep.int(1:group,.), n)
#   if (sum(tmp)<=n) . = c(n - sum(tmp[-1]),tmp[-1])
#   else . = tmp

  #. = c(n - sum(tmp[-1]),tmp[-1])
 # cat(seq(1:group),.,"\n")
  # cat("% of all inside option is ", sum(cdf_I[group])/n,"\n")
  # if ((sum(.)==n)==FALSE){
  #   print("Error occured. Sum is not 100%. Deduct good 1 by one.")
  #   cat(seq(1:group)," draws: ",.,"\n")
  #   .[1] = .[1]-1
  # }   #else if (sum(.)==n) print("Sum is 100%")
  # c = rep(seq(1:group),.)
  if (msg == TRUE){
    cat("Simulated seq is ",table(c), "\n")
    cat("Mkt shares are ",prob, "\n")
  }
  c
}
