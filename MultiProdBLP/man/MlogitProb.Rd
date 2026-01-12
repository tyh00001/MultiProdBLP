\name{MlogitProb}
\alias{MlogitProb}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Multinomial Logit Prob. for BLP-type models with X_{ijt}.
}
\description{
Calculate Multinomial Logit Prob with indivdual varying attribute X matrices; depends on cpp myMNL2 for fast speed up.
}
\usage{
MlogitProb(x)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
%%     ~~Describe \code{x} here~~
beta: preference weight (N by K)?
epsilon_J: (un)observed errors/ alternative specific constants. Dim = J
attributes.X: A list of N  matrices; each of them is an individual specific design matrix X_i of K by J.
}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
A NxK matrix of Multinomial Prob.
%%  If it is a LIST, use
%%  \item{comp1 }{Description of 'comp1'}
%%  \item{comp2 }{Description of 'comp2'}
%% ...
}
\references{
%% ~put references to the literature/web site here ~
Musalem et al.
Berry et al.
}
\author{
Tsan-Yao Huang
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
##---- Should be DIRECTLY executable !! ----
##-- ==>  Define data, use random,
##--	or do  help(data=index)  for the standard data sets.

## The function is currently defined as
function (x)
{
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }% use one of  RShowDoc("KEYWORDS")
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
