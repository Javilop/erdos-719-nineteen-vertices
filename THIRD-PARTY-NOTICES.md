# Sources and scope

The article cites Erdős's formulation of the problem of Erdős and Sauer and the link reduction by C. Davis and contributors. The earlier results used in Theorem 1 are listed in the [README](README.md).

The cyclic lower bound and the constructions of complete Steiner quadruple systems are classical. We include all eleven starters for the partial system used on eighteen vertices and check its required properties directly. No optimality or originality of the designs is claimed.

The incidence counts and parts of the checking code adapt Javi Lopez's [eighteen-point calculations](https://github.com/Javilop/erdos-719-eighteen-vertices/tree/076978b3d4eed270164cd2a12c3459c538f069a4). That work uses the same MIT license for the original code and CC BY 4.0 for the text and data.

HiGHS through SciPy was used to find multipliers for the inequalities. The proof checker needs only integer arithmetic and the Python standard library. The repository distributes no solver.
