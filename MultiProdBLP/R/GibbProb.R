gibbprob2 = function(a,b, choicef = choicef, temperature = temperature){

  choicef.a = choicef[a]
  choicef.b = choicef[b]

  if (choicef.a == choicef.b) prob.accpt = 1
  else if (choicef.a != choicef.b){

    p1 = swap.prob[a,choicef.a]
    p2 = swap.prob[b,choicef.b]
    p3 = swap.prob[a,choicef.b]
    p4 = swap.prob[b,choicef.a]

    dem = (p1*p2+p3*p4)
    if (dem < 10^-100 | is.na(dem) == TRUE | is.nan(dem) == TRUE ) prob.accpt = 1
    else prob.accpt = p3*p4/dem
    log(runif(1))<log(prob.accpt*temperature)
  }

}
  gibb3 = Vectorize(gibbprob2)
