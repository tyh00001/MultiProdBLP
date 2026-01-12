
drawInvWishartD = function(W){

    dx = dim(W)
    K = dx[2]
    N = dx[1]

    #ssq = var(y)*(N-1)
    #BSM p.30...

    #Prior: IW(K, I_k).
    #nu = K + 5 #D.f. for inverse Wishart
    nu = K + 3 #D.f. for inverse Wishart

    #ss = 1 #Scale parameter for inverse Wishart
    #ss = diag(1,K)
    ss = diag(1,K)

    bayesm::lndIWishart(nu = nu , V = ss , IW = W)

  }
