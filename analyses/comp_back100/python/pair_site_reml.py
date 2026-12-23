"""REML helpers for Fisher-z contrasts with crossed site memberships."""

import numpy as np
from scipy import linalg, optimize, sparse, stats


def sufficient(X, y, endpoints):
    n = len(y)
    _, col = np.unique(endpoints.ravel(), return_inverse=True)
    membership = sparse.csr_matrix((np.ones(2*n), (np.repeat(np.arange(n),2),col)),
                                   shape=(n,col.max()+1))
    W = np.column_stack((X,y))
    eigen, axes = linalg.eigh((membership.T@membership).toarray())
    return W.T@W, axes.T@(membership.T@W), eigen.clip(min=0), n, membership


def precision_cross(info, err, site):
    WW,P,eigen,n,_ = info
    # Woodbury form for V = err*I + site*Z*Z.T, including both sites in Z.
    ratio = site/err
    cross = (WW-P.T@((ratio/(1+ratio*eigen))[:,None]*P))/err
    logdet = n*np.log(err)+np.log1p(ratio*eigen).sum()
    return cross,logdet


def fit(blocks):
    dof = sum(b[3] for b in blocks)-blocks[0][0].shape[0]+1

    def objective(log_var, result=False):
        terms = [precision_cross(b,*v) for b,v in zip(blocks,np.exp(log_var).reshape(-1,2),strict=True)]
        cross = sum(term[0] for term in terms)
        fixed = linalg.cho_factor(cross[:-1,:-1],lower=True,check_finite=False)
        b = linalg.cho_solve(fixed,cross[:-1,-1],check_finite=False)
        if result:
            return b,linalg.cho_solve(fixed,np.eye(len(b)),check_finite=False)
        rss = cross[-1,-1]-cross[-1,:-1]@b
        return (sum(term[1] for term in terms)+2*np.log(fixed[0].diagonal()).sum()+rss)/2

    scale = np.array([b[0][-1,-1]/b[3] for b in blocks])
    fit1 = optimize.minimize(objective,np.log((scale[:,None]*[.8,.1]).ravel()),
                             method="L-BFGS-B",bounds=[(-24,2)]*(2*len(blocks)),
                             options={"ftol":1e-12,"gtol":3e-4})
    assert fit1.success,fit1.message
    fit2 = optimize.minimize(objective,np.log((scale[:,None]*[.4,.4]).ravel()),
                             method="L-BFGS-B",bounds=[(-24,2)]*(2*len(blocks)),
                             options={"ftol":1e-12,"gtol":3e-4})
    assert fit2.success and abs(fit1.fun-fit2.fun)<1e-4,(fit1,fit2)
    assert dof>0
    return (*objective(fit1.x,result=True),np.exp(fit1.x).reshape(-1,2))


def add(results, model, name, L, b, covariance):
    mean = float(L@b)
    se = float(np.sqrt(L@covariance@L))
    results.append(dict(Model=model,Contrast=name,FisherZ=mean,SE=se,
                        Lower95=mean-1.959964*se,Upper95=mean+1.959964*se,
                        PUnadjusted=2*stats.norm.sf(abs(mean/se))))

def verify_precision():
    endpoints = np.array([[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]])
    X = np.column_stack((np.ones(6),np.arange(6)))
    y = np.arange(6)**2
    info = sufficient(X,y,endpoints)
    R,logdet = precision_cross(info,.7,.3)
    Z = info[-1].toarray()
    V = .7*np.eye(6)+.3*Z@Z.T
    W = np.column_stack((X,y))
    np.testing.assert_allclose(R,W.T@linalg.solve(V,W),rtol=1e-12)
    np.testing.assert_allclose(logdet,np.linalg.slogdet(V)[1],rtol=1e-12)
