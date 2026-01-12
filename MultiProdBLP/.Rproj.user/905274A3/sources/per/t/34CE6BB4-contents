#Estimate the case when individuals' choices are observed
# at firm level.
# case = 3, (tmp.c, Z) is sampled but require no updates.

#Add FE to firms.
# Add observed demographics for beta_i.
# Call BBLP_model2 for estimation.
# Test code to include demographics for slope terms.
# Runs as clogit. So hyper_D is very small.
#Bugs found for N = 50 & case == 2... Why?

rm(list = ls())
msi = F

library(MultiProdBLP)
#library(mvtnorm) #For dmvnorm.
#library(MASS) #For mvrnorm.
#library(CppCodes)
# library(miscTools)
# library(MCMCpack)
# library(profvis)
# library(Rcpp)
if (msi){
  setwd("/panfs/roc/groups/8/knutsond/huan0462/models")
  args <- commandArgs(trailingOnly = TRUE)
  print(args)
  print(class(args[1]))
  drawN = as.numeric(args[1])
  try.case = as.numeric(args[2])
  noDemo = as.logical(args[3])
  Adaptive = T
  runPar = T
} else{
  setwd("..")
  try.case =3
  #Simulation
  Adaptive = T
  drawN =50
  runPar = F
  noDemo = F
}
#source("call_fns_panel101517.R")
#source("MCMC_fns08202017.R")
# sourceCpp("Rcpp_dmvnorm.cpp")
# sourceCpp("myDummy.cpp")

tryDim = 2
normalizedX = 0
fxeffect = F
#Simulation
seeds = 2020
set.seed(seeds)

library(randtoolbox)
halton(n = 1, dim = 1)
UseRandomBeta =T
useHalton = F
useNormDraw = T
useConstZ = F
endogX = T
drawE = T
extreme = F
if (endogX) drawE = T
panelData = F
bak_N = dim_N = 1000
constX = F
#dim_T = 20
#markets = 5
dim_T = 4
markets =50
condZ = T
repN = 1
showRuns = FALSE
print.var = FALSE
normalizedFE = F

imgname = paste("Model",Adaptive,"N",drawN,"Case",try.case,Sys.Date(),sep = "")

# library(randtoolbox)
# halton(n = 1, dim = 1)

# library(randtoolbox)
# halton(n = 1, dim = 1)
dim_firm = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) round(5)))
# dim_firm = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l) round(3+2*runif(1))))
if (constX){
  dim_product = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l) 1+4))
   menus = lapply(1:markets, function(j)
     lapply(1:dim_T, function(l) c(1,2,2,3,3)))
} else{
 #Two firms at minimum.

# #Each firm has at least two products plus one outside option.

# dim_firm = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l) 5)) #Two firms at minimum.

#Each firm has at least two products plus one outside option.
#dim_product = lapply(1:markets, function(j)
#  lapply(1:dim_T, function(l) 1+4))
dim_product = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) 1+2*dim_firm[[j]][[l]]*round(runif(1)+1)))

if (extreme) dim_product = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) 1+2*dim_firm[[j]][[l]]+1))


menus = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) c(rep(1:dim_firm[[j]][[l]]),rep(2:dim_firm[[j]][[l]]),sample(2:dim_firm[[j]][[l]], (dim_product[[j]][[l]]-2*dim_firm[[j]][[l]]+1),
           replace=T))))

##Case one: high var. across firms but low w/in firms.
# menus = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l) c(1,2,2,3,3)))

##Case two: high var. within firms but low across firms.
## Much more like in health exchnages.
# menus = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l) c(1,2,3,2,3)))

menus_FE = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    t(createNormalizedDummy(matrix(menus[[j]][[l]]),dim_firm[[j]][[l]]))))

#firm_FE = matrix(runif(5),nrow=1)
#firm_FE = matrix(c( 0, 0, 0.7990129, 0.2073603, 0.9276937),nrow = 1)
}
if (normalizedFE){
  firm_FE = matrix(c( 0, 0, 0.7990129, 0.2073603, 0.9276937),nrow = 1)
}   else firm_FE = matrix(c( 0, 0.5205918, 0.7990129, 0.2073603, 0.9276937),nrow = 1)

#***Outside good has very low shares. Let me change it.
# if (normalizedFE){
#   firm_FE = -1* matrix(c( 0, 0, 0.7990129, 0.2073603, 0.9276937),nrow = 1)
# }   else firm_FE =-1* matrix(c( 0, 0.5205918, 0.7990129, 0.2073603, 0.9276937),nrow = 1)

if (extreme) firm_FE = firm_FE*10
if (!fxeffect) firm_FE = matrix(c( 0, 0, 0, 0, 0),nrow = 1)

print(firm_FE)

menus_FE = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    t(createNormalizedDummy(matrix(menus[[j]][[l]]),dim_firm[[j]][[l]]))))

#firm_FE = matrix(runif(dim_firm[[1]][[1]]),nrow=1)
# if (normalizedFE) firm_FE = matrix(c( 0, 0, 0.7990129, 0.2073603, 0.9276937),nrow = 1)
# else firm_FE = matrix(c( 0, 0.5205918, 0.7990129, 0.2073603, 0.9276937),nrow = 1)

#One parameter stands for price.
# The other is exog.
# The rest are product-specific constants.
# One outside option.
#dim_parameter = dim_product + dim_theta
#sub.dimP = dim_parameter - 1 #Excluding outside goods.
#Three parameters. Third one is the mean preference for price.
# Second is exog. attribute; third is prod-spec. constant.
# Musalem assumes that the first parameter needs drawing.
if (tryDim == 3){
  hyper_theta = matrix(c(-1.5,-1/2,.6,1,.5,0), ncol = tryDim)
  } else if (tryDim == 2) hyper_theta = matrix(c(-1.5,-1/2,.5,0), ncol = tryDim)
if (noDemo) hyper_theta = matrix(c(-1.5,-1/2,0,0), ncol = tryDim)

#if (noDemo) hyper_theta = matrix(c(-1.5,-1/2,0,0,0,0), ncol = tryDim)
#hyper_theta = hyper_theta/4
#hyper_theta = matrix(c(-1,-1/2,1.6,1,.5,0), ncol = 3)

dim_theta = dim(hyper_theta)[1]


hyper_D = matrix(diag(1e-99,dim_theta),ncol = dim_theta)
if (UseRandomBeta){
  #hyper_D = matrix(runif(dim_theta^2)*2-1,ncol = dim_theta)

  #This one is used in my thesis.
  hyper_D = matrix(c(1.051932,0,1.0050076,0.1668963),ncol = dim_theta)
  #hyper_D = matrix(c(0.051932,0,0.0050076,0.1668963),ncol = dim_theta)

  #chol(hyper_D)
  #[,1]      [,2]
  #[1,] 1.051932 1.0050076
  #[2,] 0.000000 0.1668963
}

#hyper_D[2,2] = 1e-99
#hyper_D[1,2] = hyper_D[2,1] = 0
hyper_D = t(hyper_D)%*% hyper_D

#Variance of prod. attributes. Assume indep.
#hyper_E = t(hyper_E)%*% hyper_E

#hyper_E = matrix(c(1.5,0,0,1.5),dim_theta,dim_theta)
hyper_E = matrix(diag(0.5,dim_theta),dim_theta,dim_theta)

#Sigma matrix for prod. specific constants.
#hyper_J = diag(rep(1/2,dim_product))
hyper_J = diag(rep(0.9,2)) #Just assume prod. spec. attributes are from a common shock.

# Corr. matrix for price and product-specific attributes.
hyper_PJ = diag(c(1/3,1/3,1,1/2,1/3))

if (endogX){
#  hyper_J = diag(rep(0.5,2)) #Just assume prod. spec. attributes are from a common shock.
  #hyper_J = matrix(runif(dim_theta^2)*2,ncol = 2)/10
  hyper_J = matrix(c(.5,-0.4,0,0.3), ncol = 2)
  hyper_J = t(hyper_J)%*% hyper_J
  # condMVN(mean = rep(0,2), sigma = hyper_J, dependent.ind = 1)
  # $condMean
  # [1] 0
  #
  # $condVar
  # [,1]
  # [1,] 1.648336
}

##Theta_alpha = alpha_ij + epsilon_J
## mean_i(Theta_alpha) = 0 + epsilon_J
## var_i(Theta_alpha) = D_alpha.

## Theta_beta: same as before.

##These handles zero shares.
##SOURCE TOOLBOX.R for tables.
tables.share = tables(dim_p = dim_product)
tables.f = tables(dim_p = dim_firm)

#
# instruments.draw = function(x){
#   return(runif(dim_product))
# }

#Draw errors.
# gumbelT = lapply(1:dim_T, gumbel.draw)

#Errors for correlations btw prices and prod.
## spec. attributes.
# Xi = lapply(1:dim_T, function(i)
#   mvrnorm(dim_T, mu = rep(0,dim_product),
#           Sigma = hyper_PJ))

##Prod. spec. attributes.
#epsilon_J = lapply(1:dim_T, function(i)
#  mvrnorm(1, mu = rep(0,dim_product), Sigma = hyper_J))
#epsilon_J = lapply(1:dim_T, function(i)
#              rnorm(n = dim_product, mean = 0, sd = sqrt(hyper_J[1,1])))
#Assume firm-specific constants
# epsilon_J = lapply(1:dim_T, function(i)
#  rnorm(n = dim_product, mean = 0, sd = sqrt(hyper_J[1,1])))
if (endogX){
  Xe = lapply(1:markets, function(j) lapply(1:dim_T, function(i)
      mvrnorm(n = dim_product[[j]][[i]], mu = rep(0,2), Sigma = hyper_J)))


  epsilon_J = lapply(1:markets, function(j) lapply(1:dim_T, function(i)
    Xe[[j]][[i]][,1]))

} else epsilon_J = lapply(1:markets, function(j) lapply(1:dim_T, function(i)
  rnorm(n = dim_product[[j]][[i]], mean = 0, sd = sqrt(hyper_J[1,1]))))

if (fxeffect == TRUE){
  epsilon_J = lapply(1:markets, function(j) lapply(1:dim_T, function(i)
    firm_FE%*%menus_FE[[j]][[i]] + epsilon_J[[j]][[i]] ))
}


if (drawE ==FALSE){
  epsilon_J0 =epsilon_J = lapply(1:markets, function(j) lapply(1:dim_T, function(i)
    rep(0,dim_product[[j]][[i]])))
}
#Outside option.
for (i in 1:markets){
  for (j in 1:dim_T){
    epsilon_J[[i]][[j]][1] = 0
  }
}


# Z = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l) cbind(1,(runif(1)),rpois(1, lambda = 4))))
#
# Z = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l)
#     t(sapply(1:dim_N, function(h) (Z[[j]][[l]])))))


tmp.demo.dist = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) cbind(rnorm(2),abs(rnorm(2)))))

if (useNormDraw==TRUE){
  Z = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) cbind(1,rnorm(dim_N, mean = tmp.demo.dist[[j]][[l]][1,1], sd = tmp.demo.dist[[j]][[l]][1,2])
                                     ,rnorm(dim_N, mean = tmp.demo.dist[[j]][[l]][2,1], sd = tmp.demo.dist[[j]][[l]][2,2]))))
} else Z = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) cbind(1,(rbinom(dim_N,size = 1, prob =.6/j)),rbinom(dim_N,size = 1, prob =.8/j))))

if (panelData == TRUE){
  Z = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l) Z[[j]][[1]]))
}

if (useConstZ == T){
  bakZ = Z
  Z = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l) MultiProdBLP::rep.row(bakZ[[j]][[l]][1,],dim_N)))
  rm(bakZ)
}

if (tryDim == 2) Z = lapply(1:markets, function(j)  lapply(1:dim_T, function(l) Z[[j]][[l]][,1:2]))
#mu_theta = c(mu_alpha, hyper_theta)
betaj = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) Z[[j]][[l]]%*%t(hyper_theta) +
           mvrnorm(dim_N, mu = rep(0,dim_theta) ,
                                      Sigma = hyper_D)))

# betaj = lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l)   MultiProdBLPrep.row( hyper_theta[,1 ],dim_N)+
#            mvrnorm(dim_N, mu = rep(0,ncol(hyper_D)) ,
#                    Sigma = hyper_D)))

attributes.X = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    attributes.draw2(dim_product = dim_product[[j]][[l]])))

if (constX){
  . = attributes.X
  attributes.X = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      .[[j]][[1]]))
}
attx1 = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) matrix(attributes.X[[j]][[l]][1,], nrow = 1)))



XX = unlist(attx1)

if (endogX){
  for(j in 1:markets){
    for(l in 1:dim_T){
      attributes.X[[j]][[l]][1,] = -2*attx1[[j]][[l]][1,] + Xe[[j]][[l]][,2]
    }
  }
}

atty = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) matrix(attributes.X[[j]][[l]][1,], nrow = 1)))

matrixZ = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) cbind(t(atty[[j]][[l]]),t(attx1[[j]][[l]]))))
matrixZ = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) matrixZ[[j]][[l]][2:nrow(matrixZ[[j]][[l]]),]))

YY = unlist(atty)
lmmod = lm(YY ~ XX - 1,)
predE = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) atty[[j]][[l]] - lmmod$coefficients*attx1[[j]][[l]][1,]))
quickMod = function(q){
  q[1,1] <-0
  q
}
predE = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    quickMod(predE[[j]][[l]])))

#
# tmpX =  (lapply(1:5, function(n)
#   rbind(Z[[1]][[1]][n,2]*attributes.X[[1]][[1]][1,],
#               Z[[1]][[1]][n,3]*attributes.X[[1]][[1]][2,])))

if (tryDim == 2){
  att2 = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) lapply(1:dim_N, function(n)
    rbind(attributes.X[[j]][[l]],
      rbind(Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
            Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,])))))
} else{
 att2 =  lapply(1:dim_T, function(l) lapply(1:dim_N, function(n)
    rbind(attributes.X[[j]][[l]],
          rbind(Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
                Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
                Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],
                Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,]))))
}
#Arrange in constant1, const2, slope_11,slope_21,
# slope_12, slope_22 ...
abcde = as.numeric(hyper_theta)

#Same as beta%*%Xs
#head(t(sapply(1:5, function(h) abcde%*%att2[[1]][[1]][[h]])))
# sum(unlist(
#   lapply(1:markets, function(j)
#     lapply(1:dim_T, function(l)
#       betaj[[j]][[l]]%*%attributes.X[[j]][[l]]-
#         (t(sapply(1:dim_N, function(h)
#           abcde%*%att2[[j]][[l]][[h]])))))))
# attributes.X = attributes.draw(1)
# attributes.X = lapply(1:dim_T, function(i) attributes.X)
for (i in 1:markets){
  for (j in 1:dim_T){
    attributes.X[[i]][[j]][,1] = matrix(rep(0,dim_theta),dim_theta,1)
    #So variation is driven by unobs. attributes.
    #
   # attributes.X[[i]][[j]][,3] = attributes.X[[i]][[j]][,2]
   # attributes.X[[i]][[j]][,5] = attributes.X[[i]][[j]][,4]
  }
}


sim.data = lapply(1:markets, function(i)
  lapply(1:dim_T, function(j)
    dgp6.v2(Xi = epsilon_J[[i]][[j]], pct = TRUE,
            beta = betaj[[i]][[j]], dim_product = dim_product[[i]][[j]],
            Xs = attributes.X[[i]][[j]])))

if (drawE ==FALSE){
  epsilon_J0 =epsilon_J
}
rm(list = "betaj", "epsilon_J")

#TrueChoice= lapply(1:markets, function(i)  lapply(1:dim_T, function(j) sim.data[[i]][[j]]$data$choice))
share = lapply(1:markets, function(i)  lapply(1:dim_T, function(j) sim.data[[i]][[j]]$share))

share.firm = lapply(1:markets, function(i)  lapply(1:dim_T, function(j)
  agg.share.v2(share[[i]][[j]],menus[[i]][[j]], firms = max(dim_firm[[i]][[j]]))))

tmp.c = lapply(1:markets, function(i)
  lapply(1:dim_T, function(j) (sim.data[[i]][[j]]$data)$choice))
if (try.case==3){
  setwd("./results")
  #AggChoiceIndex in agg_index.cpp
  #Rcpp::sourceCpp('MultiProdBLP/src/agg_index.cpp')

  tmp.c = lapply(1:markets, function(i)
    lapply(1:dim_T, function(j)
      AggChoiceIndex(y = menus[[i]][[j]], z = tmp.c[[i]][[j]])))

}

if (condZ){
  #Put conditional dist. of shares here...
  . = lapply(1:markets, function(i)
    lapply(1:dim_T, function(j) cbind(tmp.c[[i]][[j]],Z[[i]][[j]])))

}

#In/out markets.
share.firm2 = lapply(1:markets, function(i)  lapply(1:dim_T, function(j) agg.share2(share[[i]][[j]])))

#
# source("call_fns_panel101517.R")
# source("MCMC_fns09162017.R")
# source("BBLP_IV1015.R")
# source("BBLP_CROSS_E3.R")
# source("call_fns_panel111517.R")
# menus[[1]][[1]]
# attributes.X[[1]][[1]]
# share[[1]][[1]]
# share.firm[[1]][[1]]

if (try.case != 0) dim_N =drawN

ini.mu = matrix(rep(0,length(hyper_theta)), ncol  = dim(hyper_D)[1])
ini.SJ = diag(rep(0.002,dim_theta))

largeZ = FALSE
largeX = TRUE
#
# runs =200
# s = runs/2 + 1
# e = runs

if (largeX==TRUE){
# bak_attributes.X =lapply(1:markets, function(j)
#   lapply(1:dim_T, function(l)
#     lapply(1:dim_N, function (i)
#       vector("list"))))
#
#
# # attributes.X = attributes.draw(1)
# # attributes.X = lapply(1:dim_T, function(i) attributes.X)
# #Need to look up the table for penalty & subsidies by income level.
#
# for (i in 1:markets){
#   for (j in 1:dim_T){
#     for(k in 1:dim_N){
#
#       bak_attributes.X[[i]][[j]][[k]] = attributes.X[[i]][[j]]
#       #  bak_attributes.X[[i]][[j]][[k]]  = matrix(rep(0,dim_theta),2,1)
#     }
#   }
# }
# ############### NOW MODIFY THIS TO MAKE IT CHANGE OVER i #############
# attributes.X = bak_attributes.X
if (try.case == 0){
  att2 = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      lapply(1: dim_N, function(n)
                      rbind( attributes.X[[j]][[l]][1,],
                             Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
                             Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],
                             attributes.X[[j]][[l]][2,],
                            Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
                            Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,]
                           ))))
} else{
  bak_Z = Z
  sampledZ = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
       sample(dim(Z[[1]][[1]])[1],
                    dim_N, replace =F)))

  if (panelData == TRUE){
    sampledZ = lapply(1:markets, function(j)
      lapply(1:dim_T, function(l) sampledZ[[j]][[1]]))
  }

  Z = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      bak_Z[[j]][[l]][sampledZ[[j]][[l]],]))


  # att2 = lapply(1:markets, function(j)
  #   lapply(1:dim_T, function(l)
  #     lapply(1:dim_N, function(n)
  #     rbind(attributes.X[[j]][[l]],
  #           rbind(Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
  #                 Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
  #                 Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],
  #                 Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,])))))
  #
  #

  print("Here")
  if (endogX){
    print("Here2")
  if(tryDim == 2){
    att2 = lapply(1:markets, function(j)
      lapply(1:dim_T, function(l)
        lapply(1: repN, function(n)
          rbind( attributes.X[[j]][[l]][1,],
                 attributes.X[[j]][[l]][2,],
                 Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
                 Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
                 predE[[j]][[l]] ))))
    att2 =  lapply(1:markets, function(j)
      lapply(1:dim_T, function(l) rep(att2[[j]][[l]],dim_N )))
    att3 = att2
    # att3 = sapply(1:markets, function(j)
    #   lapply(1:dim_T, function(l)
    #     lapply(1: dim_N, function(n)
    #       rep(att2[[j]][[l]],20 ))))

  }
    else if (tryDim == 3){
      att2 = lapply(1:markets, function(j)
      lapply(1:dim_T, function(l)
        lapply(1: dim_N, function(n)
          rbind( attributes.X[[j]][[l]][1,],
                 attributes.X[[j]][[l]][2,],
                 Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
                 Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],
                 Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
                 Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,],
                 predE[[j]][[l]]))))
if (noDemo){
  print("No slope terms for beta_i.")
  att2 = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      lapply(1: dim_N, function(n)
        rbind( attributes.X[[j]][[l]][1,],
               attributes.X[[j]][[l]][2,],
               predE[[j]][[l]]))))
   att3 = att2
    }
    att3 = att2
  }
}
  else att3 = lapply(1:markets, function(j)
    lapply(1:dim_T, function(l)
      lapply(1: dim_N, function(n)
        rbind( attributes.X[[j]][[l]][1,],
               attributes.X[[j]][[l]][2,],
               Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
               Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],

               Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
               Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,]
        ))))
  }
}

#att3 = att2
#
if (useHalton==TRUE){
h.draw = halton(n=500*dim_N, dim = 2)
v0 = qnorm(h.draw)[(499*dim_N+1):dim(h.draw)[[1]],]

h.draw = halton(n=500*dim_N*markets*dim_T, dim = nrow(hyper_theta))
v =h.draw[(499*dim_N*markets*dim_T+1):dim(h.draw)[[1]],]

v2 = cbind(c(rep(1,dim_N*markets),rep(2,dim_N*markets)), rep(1:markets),qnorm(v))
}
# bak.Z = Z
if (largeZ == TRUE){


Z = lapply(1:markets, function(a)
  lapply(1:dim_T, function(b)
    cbind(1,subset(v2,v2[,2]==a & v2[,1]==b)[,3:4])))

}
#
if (useHalton==TRUE){
Z = lapply(1:markets, function(a)
  lapply(1:dim_T, function(b)
    cbind(1,subset(v2,v2[,2]==a & v2[,1]==b)[,3:4])))

att2 = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    lapply(1:dim_N, function(n)
      rbind(attributes.X[[j]][[l]],
            rbind(Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][1,],
                  Z[[j]][[l]][n,2]*attributes.X[[j]][[l]][2,],
                  Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][1,],
                  Z[[j]][[l]][n,3]*attributes.X[[j]][[l]][2,])))))
}
tmp.c = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    tmp.c[[j]][[l]][sampledZ[[j]][[l]]]))


predE2 = predE
quickMod = function(q){
  q[1,1] <-0
  q
}
updatePredRes = function(q,newX){
  . = dim(q)
  q[.[1],] = newX
  q
}

xyz = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l)
    quickMod(predE2[[j]][[l]])))

attttx = lapply(1:markets, function(j)
  lapply(1:dim_T, function(l) lapply(1:dim_N, function(k)
    updatePredRes(att2[[j]][[l]][[k]],xyz[[j]][[l]]))))


#
rm(list = c("bak_Z","sim.data"))
library(MultiProdBLP)
runs =100000

  s = runs/2 + 1
  e = runs
  subsett = seq(from = s, to = e, by =100)

  set.seed(2020)
  #debug(BBLP_model_Z)
  if (noDemo){
    print("No slope terms for beta_i.")
    att2 = lapply(1:markets, function(j)
      lapply(1:dim_T, function(l)
        lapply(1: dim_N, function(n)
          rbind( attributes.X[[j]][[l]][1,],
                 attributes.X[[j]][[l]][2,],
                 predE[[j]][[l]]))))
    att3 = att2
  }
  #optionB = 0 and draw fixBeta as a set; otherwise set to any value.
  optionB = 1
  print(firm_FE)
 #Test code.
  att4 = loopListC(x = matrix(attributes.X[[1]][[1]][1, ], nrow = 1), att = att3[[1]][[1]], n =drawN, l = 1)

# att4 = loopListC(x = matrix(attributes.X[[1]][[1]][1, ], nrow = 1), att = att3[[1]][[1]], n = 200, l = 2)
  source("../BBLP_Sampler.R")
 # source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawEpsilons3.R')
  #source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/metroplisVar.R')
  # source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawFE_IV.R')
# source('D:/dta/Dropbox/Agg data/models/MultiProdBLP/R/drawFEBeta3.R')
   if (endogX) ini.mu =rep(0,length(ini.mu)+1) else ini.mu = rep(0,length(ini.mu))
  #if (noDemo) ini.mu = rnorm(3)

  if (extreme){


   # menus = lapply(1:markets, function(j)
   #   lapply(1:dim_T, function(l) c(1,rep(2,dim_firm[[j]][[l]]))))
    dim_firm = lapply(1:markets, function(j)
         lapply(1:dim_T, function(l)
           2))

    share.firm =  lapply(1:markets, function(i)
      lapply(1:dim_T, function(j)
        c(share.firm[[i]][[j]][1],
          sum(share.firm[[i]][[j]][-1])
          )))

  }

upIV = T

  if (noDemo) ini.mu = rep(0,3)
    if ((useConstZ & panelData == FALSE) | noDemo){
      print("No demo.")
    out2 = BBLP_MC3i(runs = runs, thinning =100, burnin = runs/2, MC3 = F,
                     startMC3 = 5000 ,  temperatures = c(1,0.999 , 0.9999), runParallel =  runPar,
                     N = length(att3[[1]][[1]]), Adaptive = Adaptive, updateLL = T, printMHrate = T,
                     attributes.X = att3, drawE = drawE, nchain = 3,
                     oldX = attributes.X, updateC = T, menus = menus, tmp.c = NULL,
                     updateZ = F, M = 2000, randomBeta = UseRandomBeta, updateIV = upIV,
                     theta_mu = ini.mu, menus_FE=menus_FE, usePanelBeta = panelData,
                     Sigma_J = ini.SJ, fxeffect = fxeffect,
                     bigD = diag(rep(2,1)), AdjMH = 500, matrixZ = matrixZ,
                     largeZ = FALSE, largeX= TRUE, printBeta = TRUE,
                     case = try.case)
  } else{
    out2 = BBLP_MC3i(runs = runs, thinning =100, burnin = runs/2, MC3 = F, sequentialUpdate = F,
                                    startMC3 = 20000 ,  temperatures = c(1,0.999 , 0.9999), runParallel =  runPar,
                                    N = length(att3[[1]][[1]]), Adaptive = Adaptive, updateLL = T, printMHrate = T,
                                    attributes.X = att3, drawE = drawE, nchain = 3,
                                    oldX = attributes.X, updateC = T, menus = menus, tmp.c = NULL,
                                    updateZ = F, M = 2000, randomBeta = UseRandomBeta,
                                    theta_mu = ini.mu, menus_FE=menus_FE, Ada2 = F, updateIV = upIV,
                                    Sigma_J = ini.SJ, fxeffect = fxeffect, usePanelBeta = panelData,
                                    bigD = diag(0.002,2), AdjMH = 500,  matrixZ = matrixZ,
                                    largeZ = FALSE, largeX= TRUE, printBeta = TRUE,
                                    case = try.case)
  }
#
#   out2 = BBLP_MC3b(runs = runs, thinning =100, burnin = runs/2, MC3 = F,
#                   startMC3 = 25000 ,  temperatures = c(1,0.999 , 0.9999), runParallel =  runPar,
#                   N = dim_N, Adaptive = Adaptive, updateLL = T,
#                   attributes.X = att2, drawE = drawE, nchain = 3,
#                   oldX = attributes.X, updateC = F, menus = menus,
#                   updateZ = F, M = 2000, randomBeta = UseRandomBeta,
#                   theta_mu = rep(0,7), menus_FE=menus_FE,
#                   Sigma_J = ini.SJ, fxeffect = fxeffect,
#                   bigD = diag(rep(1,1)),
#                   largeZ = FALSE, largeX= TRUE, printBeta = TRUE,
#                   case = try.case)

  subsett = seq(from = 1, to = nrow(out2$param), by =1)
  print(mean(out2$ll[subsett]))
        print(colMeans(out2$param[subsett,]))
  print(apply(out2$param[subsett,],2,function(l)
    (quantile(l,c(.025,.975)))))
  print(as.numeric(hyper_theta))
  print(c(as.numeric(t(hyper_theta)),hyper_D[lower.tri(hyper_D,diag=TRUE)]))
  print(cat(quantile(out2$ll[subsett],c(.025,.975))))
  print(hyper_J)
  ####
  # Correlation of (X,Y), rho : = cov(X,Y)/(S_x * S_y)
  # conditional mean of X on Y := Ex + rho*S_x/s_y * (Y-Ey)
  # and Var(X|Y) = (1-rho^2)var(x)

  print(colMeans(out2$param_FE[subsett,]))

  print(firm_FE)
save.image(file = paste("TestIV",imgname,".Rdata",sep = ""))
