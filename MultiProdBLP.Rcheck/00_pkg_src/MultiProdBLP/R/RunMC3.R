
RunMC3 = function(temperature){

temp_error = lapply(1:markets, function(k) lapply(1:dim_T, function(t)
  beta0[[k]][[t]] - rep.row(theta_mu0,dim_N)))
#Residual in long form.
errors = do.call(rbind,lapply(1:markets, function(i)
  do.call(rbind,temp_error[[i]])))

#debug(myGibbsD.draw)
#bigD0 = myGibbsD.draw(mu_beta,beta)
# bigD0 = myGibbsD.draw(theta_mu0,do.call(rbind,beta0))
#print(halton(n = 1000, dim = 2, normal = FALSE))
#bigD0 = myGibbsD.draw(c(rep(0,nparamMu)),errors)
bigD0 = MultiProdBLP::myGibbsD.draw(c(rep(0,nparamMu)),errors)
#print(bigD0)
#library(parallel)
# if (case == 1 | case == 2){
#
#   theta.draw = lapply(1:markets, function(k)
#     lapply(1:dim_T , function(t)
#       myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
#                        choice = choice0[[k]][[t]],
#                        Xi0 = epsilon_J0[[k]][[t]],
#                        rho = rho2,
#                        dim_T = Ts,
#                        mu = theta_mu0,
#                        bigD = bigD0 ,
#                        attributes.X = attributes.X[[k]][[t]],
#                        case = case, Adaptive = Adaptive, runs = l)))
# }
# else if (case == 3 | case == 4){
#   theta.draw = lapply(1:markets, function(k)
#     lapply(1:dim_T , function(t)
#       myMHbeta.draw.v2(coeff_theta0 = beta0[[k]][[t]],
#                        choice = choice.f[[k]][[t]],
#                        Xi0 = epsilon_J0[[k]][[t]],
#                        rho = rho2,
#                        dim_T = Ts, menu0 = menus[[k]][[t]],
#                        mu = theta_mu0,
#                        bigD = bigD0,
#                        attributes.X = attributes.X[[k]][[t]],
#                        cas = case, Adaptive = Adaptive, runs = l)))
# }
#
# #stopCluster(cl)
# #Updated theta0 = (alpha_ijt+e_jt, beta_it)
# beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))
#
# #08202017 Not sure why this did not work.
# acc.rate2 =do.call(rbind,
#                    lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
#                      theta.draw[[k]][[t]]$acc.rate)))
# acc.rate2 = mean(as.numeric(acc.rate2))
#

theta.draw = lapply(1:markets, function(m)  lapply(1:dim_T, function(t)
  MultiProdBLP::drawBeta(coeff_theta0 = beta0[[m]][[t]] ,
                    choice = tmp.choice0[[m]][[t]] ,
                    Xi0 = matrix(epsilon_J0[[m]][[t]], nrow = 1) ,
                    rho =  rho2,
                    dim_T = Ts, menu0 = menus[[m]][[t]] ,
                    mu = theta_mu0, temperature= temperature,
                    bigD = bigD0,
                    attributes.X = attributes.X[[m]][[t]] ,
                    case = case, Adaptive = Adaptive, runs = l)))

beta0 = lapply(1:markets, function(k) lapply(1:dim_T,  function(t) theta.draw[[k]][[t]]$theta))

acc.rate2 =do.call(rbind,
                   lapply(1:markets, function(k) lapply(1:dim_T,  function(t)
                     theta.draw[[k]][[t]]$acc.rate)))
#acc.rate2 = mean(as.numeric(acc.rate2))
acc.rate2 = mean(unlist(acc.rate2))
#
#
#print(acc.rate1)

#print(acc.rate2)


#alpha0 = Xi0
#beta0 = theta0


# if (case == 3 | case == 4 ) choice.f =
#   lapply(1:markets, function(k)
#     lapply(1:dim_T, function(j)
#       decision8.draw(choice.f[[k]][[j]],
#                      beta0 = beta0[[k]],
#                      attributes.X = attributes.X[[k]][[j]],
#                      epsilon_J = epsilon_J0[[k]][[j]],
#                      case = case)))
# else if (case == 2){
#   choice0 = lapply(1:markets, function(k)
#     lapply(1:dim_T, function(j)
#       decision8.draw(choice0[[k]][[j]],
#                      beta0 = beta0[[k]],
#                      attributes.X = attributes.X[[k]][[j]],
#                      epsilon_J = epsilon_J0[[k]][[j]],
#                      case = case)))
# }




###Draw theta_i by MH given choice, Sigma_J, theta_mu, bigD.
### Inputs are demeaned mu, demeaned theta,
### Sigma_J, D and xi.
### Returns theta_mu0 = (alpha_ijt + epsilon_jt , beta)
#debug(myMH8Xi3.draw)
#print(var(as.numeric(do.call(rbind,epsilon_J0))))
#AcceptXi =   runif(n = 1)

  #Add dimk1 = total_inside_good
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      drawAlpha4(beta0 = beta0[[k]][[i]] ,
                 dimk1 = total_inside_good,
                 choice = tmp.choice0[[k]][[i]],
                 Xi0 = matrix(epsilon_J0[[k]][[i]],nrow=1),runs = l,
                 Sigma_J0 = Sigma_J0 ,
                 Adaptive = F, temperature= temperature,
                 rho = rho1,  menu0 = menus[[k]][[i]],
                 attributes.X = attributes.X[[k]][[i]],
                 case = case)))
  #    acc.rate1 = sub.Xi[[1]]$acc.rate
  #
  #
  acc.rate1 =mean(unlist(
    lapply(1:markets, function(k)  lapply(1:dim_T, function(h)
      sub.Xi[[k]][[h]]$acc.rate))))
  epsilon_J0  = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i)
      sub.Xi[[k]][[i]]$epsilon_J0))
  #print(epsilon_J0[[1]][[1]])
  sub.Xi = lapply(1:markets, function(k)
    lapply(1:dim_T, function(i) epsilon_J0[[k]][[i]][2:dim_product[[k]][[i]]]))
  #

#This call using MultiProdBLP::myGibbsD.draw might be weird...
#Sigma1 = ninvGamma2(0,as.matrix(unlist(sub.Xi)))
Sigma1 = MultiProdBLP::myGibbsD.draw(0,matrix(unlist(sub.Xi),ncol=1))[1,1]
#So far I've assumed an identical distribution for unobserved errors.
Sigma_J0 = Sigma1*diag(1,2)

}
