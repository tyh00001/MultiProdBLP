simData = function(markets, dim_T){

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
      attributes.X[[j]][[l]][1,] = 1.5*attx1[[j]][[l]][1,] + Xe[[j]][[l]][,2]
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

}
