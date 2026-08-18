segreIdeal = (n,m) -> (
    S = QQ[z_(0,0)..z_(n,m)];
    M = matrix for i from 0 to n list for j from 0 to m list z_(i,j);
    I = minors(2,M)
)

segreCodomainDim = (n,m) -> (n+1)*(m+1) - 1;
segreDim = (n,m) -> n+m;
segreCodim = (n,m) -> m*n;

numberQuadrics = (n,m) -> binomial(n+1,2)*binomial(m+1,2);

lowerBoundQP = (m,n) -> (
    quadrics = numberQuadrics(m,n);
    k = 1;
    rhs = m*n*k - k*(k-1)/2;
    while rhs < quadrics do (
        k = k+1;
        rhs = m*n*k - k*(k-1)/2;
        );
    return k
    )
    
sampleSegrePoint = (m,n) ->(
    x = matrix {for i from 0 to m list random 100_QQ};
    y = matrix {for i from 0 to n list random 100_QQ};
    (transpose x)*y
    )

genGrads = (I) -> for gen in flatten entries gens I list diff(vars S, gen)

expectedLoss = (n,m,k) -> (
    I = segreIdeal(n,m);
    c = codim I;
    maxLoss = c*k - sum toList(0..(k-1));
    min {maxLoss, numberQuadrics(n,m)}
    )

sampledLoss = (n,m,k) -> (
    I = segreIdeal(n,m);
    gradI = genGrads I;
    
    projectionPoints = for i from 1 to k list sampleSegrePoint(n,m);
    gradEvalList = for point in projectionPoints list apply(gradI, del-> transpose sub(del, flatten transpose point));
    gradEvals = matrix gradEvalList;
    rank gradEvals
    )

--Verifies the lower bound on the quadratic persistence by sampling. 
verifyLowerBound = (m,n) -> (
    k = lowerBoundQP(m,n);
    sampledLoss(m,n,k)==numberQuadrics(m,n)
    )

--Example Usage
verifyLowerBound(3,7)

--Dimension of ideal after projection from k points in exceptional cases
--(3,6)
k36 = lowerBoundQP(3,6);
for k from 1 to k36+1 list numberQuadrics(3,6) - expectedLoss(3,6,k)
for k from 1 to k36+1 list numberQuadrics(3,6) - sampledLoss(3,6,k)

--(3,9)
k39 = lowerBoundQP(3,9);
for k from 1 to k39+1 list numberQuadrics(3,9) - expectedLoss(3,9,k)
for k from 1 to k39+1 list numberQuadrics(3,9) - sampledLoss(3,9,k)

--(3,12)
k312 = lowerBoundQP(3,12);
for k from 1 to k312+1 list numberQuadrics(3,12) - expectedLoss(3,12,k)
for k from 1 to k312+1 list numberQuadrics(3,12) - sampledLoss(3,12,k)

--Checking the rank of the jacobian in extreme ray construction
checkTraceFreeRank = (n) -> (
    y = symbol y;
    R = QQ[y_0..y_(n+1)];
    a = apply(0..n, i -> i);

    row0 = toList apply(0..n, j -> y_j);
    row1 = toList apply(0..n, j -> y_(n+1) + a_j * y_j);
    row2first = toList apply(0..n-1, j -> y_(n+1) + (1 / (a_j - a_n)) * y_n);
    row2last  = sum(0..n-1, i -> (1 / (a_i - a_n)) * R_i);
    row2      = row2first | {row2last};
    M = matrix {row0, row1, row2};
   
    minorsM = gens minors(2, M);
    B2 = basis(2, R);
    coeffMatrix = (coefficients(minorsM, Monomials => B2))#1;
    rk = rank coeffMatrix;
    
    expectedDim = (n + 3) * (n + 2) // 2 - 1;
    rk == expectedDim
);

for n from 3 to 60 do (
    print n;
    print checkTraceFreeRank(n)
    )











