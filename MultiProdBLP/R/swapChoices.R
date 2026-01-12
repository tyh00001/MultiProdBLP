#Modify decisionDx4.Draw from DemoX6*.R
swapChoices = function(c0, beta0, attributes.X,
  menus0 ,epsilon_J, updateLL = F, matchDemo = NULL,
  largeX = FALSE, temperature = 1,
  case = 3){
  #swtch <- function(x,i,j) {x[c(i,j)] <- x[c(j,i)]; x}
  #swtch = compiler::cmpfun(swtch)

  dim_N = length(c0)
  #Ns = dim_N/2
  #choicef = c0
  #pairs = split(sample(1:dim_N),rep(1:(dim_N/2),each=2))
  #pairs = unlist(pairs, use.names = FALSE)
  pairs = sample(1:dim_N)
  odd = pairs[seq(from =1,to=dim_N,by = 2)]
  even = pairs[seq(from =2,to=dim_N,by = 2)]
  #accept.rate = rep(FALSE, length(beta0))
  #Switch choice if pairs are not in the same
  # company.
  #acc.prob = runif(1)

  # swap.prob = MlogitProb(beta  = beta0, attributes = attributes.X,epsilon_J = epsilon_J)
  # #swap.prob = swap.prob/rowSums(swap.prob)
  # if (case == 3) swap.prob = agg.share.prob.v2(swap.prob,menus = menusf)
  # if (case == 4) swap.prob = agg.share.prob2(swap.prob)

    if (largeX == FALSE) swap.prob = myMNL(x = beta0,y = attributes.X ,z = epsilon_J)
    else swap.prob = myMNL2(x = beta0, att = attributes.X ,z = epsilon_J)

#    swap.prob = exp_U/rowSums(exp_U)
    #print(head(Ly.b))
    if (case == 3) swap.prob = AggMNL(y = menus0, Xbeta = swap.prob)




  #print(swap.prob)

  #print(dim(swap.prob))
  #print(length(swap.prob))
  #choice0 = choice.f
  #choicef = choice.f
  #print(head(choice.f))
    gibbprob = function(a,b){
      # swap.choice = pairs[[i]]
      # a = swap.choice[1]
      # b = swap.choice[2]
      choicef.a = c0[a]
      choicef.b = c0[b]
      #print(choicef.a)
      #print(choicef.b)
      # if  (labelSwitch == FALSE){
      #   ##Check if choices are for the same firm.
      #   if (choicef.a == 1 | choicef.b == 1){
      #     choice0[a]= choicef.a
      #     choice0[b]= choicef.b
      #   }
      #   else if (choicef.a != choicef.b){
      #     #print(choicef.a != choicef.b)
      #     #Modify here for MH.
      #     #Calculate the prob. of eq. (13).
      #     #If reject, then keep original draws.
      #
      #     p1 = swap.prob[a,choicef.a]
      #     p2 = swap.prob[b,choicef.b]
      #     p3 = swap.prob[a,choicef.b]
      #     p4 = swap.prob[b,choicef.a]
      #
      #     dem = (p1*p2+p3*p4)
      #     if (dem < 10^-100 | is.na(dem) == TRUE | is.nan(dem) == TRUE ){
      #       dem = 10^-100
      #       p1 = p2 = p3= p4 = 1/4
      #       prob.accpt = 1
      #     }
      #     else prob.accpt = p1*p2/dem
      #     #print(p1)
      #     #print(p2)
      #     #print(dem)
      #     #print(prob.accpt)
      #     if (runif(1) > prob.accpt){
      #       #print(i)
      #       accept.rate[i] = TRUE
      #       choice0[a]= choicef.b
      #       choice0[b]= choicef.a
      #     }
      #   }

      #else if (labelSwitch == TRUE){
      ##Check if choices are for the same firm.
      if (choicef.a == choicef.b) prob.accpt = 1
      else if (choicef.a != choicef.b){
        #print(choicef.a != choicef.b)
        #Modify here for MH.
        #Calculate the prob. of eq. (13).
        #If reject, then keep original draws.

        p1 = swap.prob[a,choicef.a]
        p2 = swap.prob[b,choicef.b]
        p3 = swap.prob[a,choicef.b]
        p4 = swap.prob[b,choicef.a]

        dem = (p1*p2+p3*p4)
        if (dem < 10^-100 | is.na(dem) == TRUE | is.nan(dem) == TRUE ){
          #dem = 10^-100
          #p1 = p2 = p3= p4 = 1/4
          prob.accpt = 1
        }
        else prob.accpt = p3*p4/dem
      }
      #print(p1)
      #print(p2)
      #print(dem)
      #print(prob.accpt)
      # True for Switch.
      return(log(runif(1))<temperature*log(prob.accpt) )
    }
#undebug(gibbprob)
    gibb2 = Vectorize(gibbprob)
    #swa = sapply(1:Ns, function(j) gibbprob(a = odd[j], b=even[j]))
    #swa = unlist(Map(gibbprob,odd, even))
    swa = gibb2(odd,even)
   # print(sum(swa0-swa))
#    print(sum(swa))
  #Swa is a vector of true or false.
    c = swtch(c0,odd*swa,even*swa)

  if (!updateLL) c
    else list(c0 = c, ll = log(mnl(Xbeta = swap.prob, y = c)) )
}
