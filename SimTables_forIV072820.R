
rm(list = ls())
#Pull out 400,000 to 700,000 iterations by every 500 draws. 600 rows per model.
collectOutputs = function(dta,b){
#   function(a,b){
    library("bayesplot")
    library("ggplot2")
    library(xtable)
    library("rstanarm")
    library(MCMCvis)
    source('D:/dta/Dropbox/Agg data/models/myMCMCTrace.R')
    library(coda)
    library(MCMCvis)
#     runN = a
     noD = b
     #if (noD) dtaDate = "03-29"
     #else dtaDate = "03-05"
     # dtaDate = "02-13"
     dtaDate = "07-23"
     #load("FALSEN50Case22020-07-23.Rdata")
     dtapath = "D:/dta/Dropbox/Agg data/models/results/"

     runResult0 = paste0(dtapath,"TestIVModelV",dta,"N50Case", noD,"2020-",dtaDate,".Rdata")
     runResult1 = paste0(dtapath,"TestIVModelV",dta,"N100Case",noD,"2020-",dtaDate,".Rdata")
     runResult2 = paste0(dtapath,"TestIVModelV",dta,"N150Case",noD,"2020-",dtaDate,".Rdata")
   #  runResult3 = paste0(dtapath,"TestIVModelV",dta,"N",runN,"Case",noD,"2020-",dtaDate,".Rdata")
    #                                                                                  
    #       if (dta == "FALSE"){
    # } else{
    #   runResult0 = paste0(c(dtapath,"TestIVModelV",IV,"N",runN,"Case",noD,"2020-",dtaDate,".Rdata")
    #   runResult1 = paste0(c(dtapath,"TestIVModelV",IV,"N",runN,"Case",noD,"2020-",dtaDate,".Rdata")
    #   runResult2 = paste0(c(dtapath,"TestIVModelV",IV,"N",runN,"Case",noD,"2020-",dtaDate,".Rdata")
    #   runResult3 = paste0(c(dtapath,"TestIVModelV",IV,"N",runN,"Case",noD,"2020-",dtaDate,".Rdata")
    # }
  zzz = vector("list",3)
  fff = vector("list",3)
  B2  = vector("list",3)


  load(runResult0)
  print(imgname)

  rho = hyper_J[1,2]/sqrt(hyper_J[2,2]*hyper_J[1,1])
  hyper_theta
  # if(noD){
  #   colvar <- c("prem","MOOP",
  #               "condMean_v",
  #               "var_prem","cov","var_moop", "condVar_v")
  #   refgrp = c(as.numeric(hyper_theta[,1]),hyper_J[1,2]/hyper_J[2,2],
  #              hyper_D[lower.tri(hyper_D,diag=TRUE)],
  #              (1-rho^2)*hyper_J[1,1])
  # } else{
  #   colvar <- c("prem","MOOP","age*prem","age*MOOP",
  #               "condMean_v",
  #               "var_prem","cov","var_moop", "condVar_v")
  #   refgrp = c(as.numeric(hyper_theta),hyper_J[1,2]/hyper_J[2,2],
  #              hyper_D[lower.tri(hyper_D,diag=TRUE)],
  #              (1-rho^2)*hyper_J[1,1])
  # 
  # }
  # 
  
  colvar <- c("prem","MOOP",
              "condMean_v",
              "var_prem","cov","var_moop", "condVar_v")
  refgrp = c(as.numeric(hyper_theta)[1:2],hyper_J[1,2]/hyper_J[2,2],
             hyper_D[lower.tri(hyper_D,diag=TRUE)],
             (1-rho^2)*hyper_J[1,1])
  
  # colFirm = c("FE_Firm1","FE_Firm2","FE_Firm3",
  #             "FE_Firm4")
  # refgrp.f  = firm_FE[2:length(firm_FE)]

  sz = seq(1:dim(out2$param)[1])
 # sz = seq(from = 1, to = dim(out2$param)[1], by = 5)
 # sz = sz[1:600]
  xyz = out2$param[sz,]
  colnames(xyz) <- colvar
# 
#   estFE3 = out2$param_FE[sz,2:dim(out2$param_FE)[2]]
#   colnames(estFE3) <- colFirm
  #fff[[1]] = as.mcmc(estFE3)
  zzz[[1]] = as.mcmc(xyz)
  length.draw = nrow(zzz[[1]])
  #mean((zzz[[1]] - rep.row(refgrp,length.draw))^2) + mean((fff[[1]] - rep.row(refgrp.f,length.draw))^2)
  # B2[[1]] = apply(((zzz[[1]] - rep.row(refgrp,length.draw))^2) +
  #                 mean((fff[[1]] - rep.row(refgrp.f,length.draw))^2),2,mean)

  load(runResult1)
  print(imgname)

  xyz = out2$param[sz,]
  colnames(xyz) <- colvar
  zzz[[2]] = as.mcmc(xyz)
  # estFE3 = out2$param_FE[sz,2:dim(out2$param_FE)[2]]
  # colnames(estFE3) <- colFirm
  # fff[[2]] = as.mcmc(estFE3)
  # B2[[2]] = apply(((zzz[[2]] - rep.row(refgrp,length.draw))^2) +
  #                   mean((fff[[2]] - rep.row(refgrp.f,length.draw))^2),2,mean)

  load(runResult2)
  print(imgname)

 # if (runN == 200 & noD == FALSE) sz = seq(1:600)
  xyz = out2$param[sz,]
  colnames(xyz) <- colvar
  zzz[[3]] = as.mcmc(xyz)
  # estFE3 = out2$param_FE[sz,2:dim(out2$param_FE)[2]]
  # colnames(estFE3) <- colFirm
  # fff[[3]] = as.mcmc(estFE3)
  # B2[[3]] = apply(((zzz[[3]] - rep.row(refgrp,length.draw))^2) +
  #                   mean((fff[[3]] - rep.row(refgrp.f,length.draw))^2),2,mean)

  # load(runResult3)
  # print(imgname)
  # 
  # xyz = out2$param[sz,]
  # colnames(xyz) <- colvar
  # zzz[[4]] = as.mcmc(xyz)
  # estFE3 = out2$param_FE[sz,2:dim(out2$param_FE)[2]]
  # colnames(estFE3) <- colFirm
  # fff[[4]] = as.mcmc(estFE3)
  # B2[[4]] = apply(((zzz[[4]] - rep.row(refgrp,length.draw))^2) +
  #                   mean((fff[[4]] - rep.row(refgrp.f,length.draw))^2),2,mean)
# B2 = lapply(1:4, function(j)
#    (apply(cbind(zzz[[j]],fff[[j]]),2,mean)-c(refgrp,refgrp.f))^2
#   )

B2 = lapply(1:length(zzz), function(j)
  (apply(cbind(zzz[[j]]),2,mean)-c(refgrp))^2
)
  # mse = sapply(1:length(zzz), function(kk)
  #   mean((zzz[[kk]] - rep.row(refgrp,length.draw))^2) +
  #     mean((fff[[kk]] - rep.row(refgrp.f,length.draw))^2)
  # )
  #
mse = sapply(1:length(zzz), function(kk)
  mean((zzz[[kk]] - rep.row(refgrp,length.draw))^2))


  # mse = sapply(1:length(zzz), function(kk)
  #   mean((zzz[[kk]] - rep.row(refgrp,length.draw))^2) +
  #     mean((fff[[kk]] - rep.row(refgrp.f,length.draw))^2)
  # )
  # bias = sapply(1:length(zzz), function(kk)
  #   mean(  c(apply(zzz[[kk]],2,mean) - refgrp ,
  #   apply(fff[[kk]],2,mean) - refgrp.f)))
  # bias = sapply(1:length(zzz), function(kk)
  #   mean(  c( apply((zzz[[kk]]- refgrp)^2,2,mean)  ,
  #            apply((fff[[kk]]- refgrp.f)^2,2,mean) )))
  bias = sapply(1:length(zzz), function(kk)
    mean(  c( apply((zzz[[kk]]- refgrp)^2,2,mean)  )))
  
  # refgrp = c(as.numeric(hyper_theta),hyper_J[1,2]/hyper_J[2,2],
  #            hyper_D[lower.tri(hyper_D,diag=TRUE)],
  #            (1-rho^2)*hyper_J[1,1])
  zzzz = mcmc.list(zzz)
#  ffff = mcmc.list(fff)
  # varnames(zzzz) <-  c("prem","MOOP","age*prem","age*MOOP",
  #                      "condMean_v",
  #                      "var_prem","cov","var_moop", "condVar_v")
  varnames(zzzz) <- colvar
 # varnames(ffff) <- colFirm
  names(zzzz) <- mdensity <- c("N50","N100","N150")
  #names(ffff) <- mdensity

  #Individual vs. BBLP

  # chain02 = mcmc.list(zzzz$Scenario1,zzzz$Scenario3)
  # #Individaul,Firm share vs  BBLP, Firm share
  # chain13 = mcmc.list(zzzz$Scenario2,zzzz$Scenario4)
  # 
  # chain02f = mcmc.list(ffff$Scenario1,ffff$Scenario3)
  # chain13f = mcmc.list(ffff$Scenario2,ffff$Scenario4)

  # dim_N = runN
  #Add options for legends and unions of ranges of x-axes.
  setwd("D:/dta/Dropbox/Agg data/doc")
  # myMCMCtrace(chain02,type = 'density', open_pdf = F, case = dta,
  #           gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #           filename = paste0(dta,"VarChains02N",dim_N,"demo",noDemo,dtaDate),
  #           legendnames  = c("Scenario 1","Scenario 3"))
  # 
  # myMCMCtrace(chain13,type = 'density', case = dta,
  #           gvals = refgrp,ind = T, pdf = T,  open_pdf = F,
  #           filename = paste0(dta,"VarChains13N",dim_N,"demo",noDemo,dtaDate),
  #           legendnames  = c("Scenario 2","Scenario 4"))
  # 
  # myMCMCtrace(zzzz,type = 'density', open_pdf = F,case = dta,
  #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"VarChainsN",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # # MCMCtrace(zzzz,type = 'density', open_pdf = F, case = dta,
  # #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  # #             filename = paste0(dta,"VarChainsN",dim_N,"demo",noDemo,dtaDate),
  # #             legendnames  = mdensity)
  # myMCMCtrace(chain02f,type = 'density', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"VarChains02fN",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = c("Scenario 1","Scenario 3"))
  # 
  # myMCMCtrace(chain13f,type = 'density', case = dta,
  #             gvals = refgrp.f,ind = T, pdf = T,  open_pdf = F,
  #             filename = paste0(dta,"VarChains13fN",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = c("Scenario 2","Scenario 4"))
  # 
  # myMCMCtrace(ffff,type = 'density', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"VarChainsfN",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(zzzz$Scenario1),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace1",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # myMCMCtrace(mcmc.list(ffff$Scenario1),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace1f",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(zzzz$Scenario2),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace2",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(ffff$Scenario2),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace2f",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(zzzz$Scenario3),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace3",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(ffff$Scenario3),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace3f",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # 
  # myMCMCtrace(mcmc.list(zzzz$Scenario4),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace4",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  # myMCMCtrace(mcmc.list(ffff$Scenario4),type = 'both', open_pdf = F, case = dta,
  #             gvals = refgrp.f, ind = T, pdf = T, col_txt = 'red',
  #             filename = paste0(dta,"Trace4f",dim_N,"demo",noDemo,dtaDate),
  #             legendnames  = mdensity)
  collectTable = function(k){
#    loc1 = length(B2[[k]])
    loc2 = ncol(zzzz[[k]])

  parta = print(apply(zzzz[[k]],2,function(l)
    (quantile(l,c(.025,.5,.975)))))
#print(B2[[k]][1:loc2])
  partb = print(apply(zzzz[[k]],2,function(l)
    rbind(mean(l),sd(l))))
  . = rbind(parta[1,],partb[1,],parta[2:3,],
                partb[2,],B2[[k]][1:loc2])
 # print(.)
  rownames(.) = c("2.5%", "mean", "median", "97.5%", "sd","Bias^2")
  .
  }

  collectTable.f = function(k){
    loc1 = length(B2[[k]])
    loc2 = loc1 - ncol(ffff[[k]]) + 1
    parta = print(apply(ffff[[k]],2,function(l)
      (quantile(l,c(.025,.5,.975)))))

    partb = print(apply(ffff[[k]],2,function(l)
      rbind(mean(l),sd(l))))
    . = rbind(parta[1,],partb[1,],parta[2:3,],
              partb[2,],B2[[k]][loc2:loc1])
    rownames(.) = c("2.5%", "mean", "median", "97.5%", "sd","Bias^2")
    .
  }
  #debug(collectTable.f)


  . = lapply(1:3, collectTable)
  . = rbind(do.call(rbind,.), refgrp)
#. = rbind(.,refgrp)
     rownames(.) = c("2.5\\%", "mean", "median", "97.5\\%", "sd","Bias^{2}",
                  "2.5\\%", "mean", "median", "97.5\\%", "sd","Bias^{2}",
                  "2.5\\%", "mean", "median", "97.5\\%", "sd","Bias^{2}","\\Theta")

  namRow = c("2.5%", "mean", "median", "97.5\\%", "sd","Bias^{2}",
                 "2.5\\%", "mean", "median", "97.5\\%", "sd","Bias^{2}",
                 "2.5\\%", "mean", "median", "97.5\\%", "sd","Bias^{2}","\\Theta")
  # print(xtable(data.frame(q=namRow,as.data.frame(.)), type = "latex",
  #              tabular.environment="longtable"),
  #       file = paste0(dta,"VarTableN",dim_N,"demo",noDemo,dtaDate,".tex"),
  #        include.rownames = F)



  print(xtable(., type = "latex",
               tabular.environment="longtable"),
        file = paste0("simIV",dta,"Case",noD,dtaDate,".tex"),
        include.rownames = T)

#   bakTable = .
#   #Firm FE
#   . = lapply(1:4, collectTable.f)
#   . = rbind(do.call(rbind,.), refgrp.f)
# #class(.)
#   print(xtable(., type = "latex", tabular.environment="longtable"),
#         file = paste0(dta,"VarTablefN",dim_N,"demo",noDemo,dtaDate,".tex"))
# 
#   newTable = cbind(bakTable,.)
#   print(xtable(newTable, type = "latex", tabular.environment="longtable"),
#         file = paste0(dta,"VarTableAllN",dim_N,"demo",noDemo,dtaDate,".tex"))
# 

    return(rbind(mse,bias))
    }


#collectOutputsL = collectOutputs("FALSE")
#collectOutputsH = collectOutputs("TRUE")
#mseH = matrix(nrow = 4, ncol = 3)
#mseL = matrix(nrow = 6, ncol = 3)
##biasH = matrix(nrow = 6, ncol = 3)
#biasL = matrix(nrow = 6, ncol = 3)

cnt = 1

# for(y in c(FALSE)){
#   for (x in c(200)){
#     print(c(x,y,cnt))
#     mseH[cnt,]  =collectOutputsH(a = x, b = y)
#
#     mseL[cnt,]  =collectOutputsL(a = x, b = y)
#     cnt= cnt + 1
#   }
# }
#

#mseH = matrix(nrow = 6, ncol = 3)
cnt = 1
for(x in c(TRUE,FALSE)){
for (y in c(2,3)){

  print(c(x,y,cnt))
  getOut = collectOutputs(dta = x, b = y)
#  mseH[cnt,]  = getOut(dta = x, b = y)[1,]
#  biasH[cnt,]  = getOut(dta = x, b = y)[2,]

  cnt= cnt + 1
  }
}

# mseL = matrix(nrow = 6, ncol = 4)
# cnt = 1
# for(y in c(TRUE,FALSE)){
# for (x in c(50,100,200)){
#     print(c(x,y,cnt))
#     mseL[cnt,]  =collectOutputsL(a = x, b = y)[1,]
#     biasL[cnt,]  =collectOutputsL(a = x, b = y)[2,]
# 
#     cnt= cnt + 1
#   }
# }
# 
# mseNoD = matrix(nrow = 6, ncol = 4)
# mseWithD = matrix(nrow = 6, ncol = 4)
# #W/o Interaction terms.
# mseNoD[c(1,2,3),] = mseL[c(1,2,3),]
# mseNoD[c(4,5,6),] = mseH[c(1,2,3),]
# #With interaction terms.
# mseWithD = matrix(nrow = 6, ncol = 4)
# mseWithD[c(1,2,3),] = mseL[c(4,5,6),]
# mseWithD[c(4,5,6),] = mseH[c(4,5,6),]
# 
# #####################
# biasNoD = matrix(nrow = 6, ncol = 4)
# biasWithD = matrix(nrow = 6, ncol = 4)
# biasNoD[c(1,2,3),] = biasL[c(1,2,3),]
# biasNoD[c(4,5,6),] = biasH[c(1,2,3),]
# #With interaction terms.
# biasWithD = matrix(nrow = 6, ncol = 4)
# biasWithD[c(1,2,3),] = biasL[c(4,5,6),]
# biasWithD[c(4,5,6),] = biasH[c(4,5,6),]
