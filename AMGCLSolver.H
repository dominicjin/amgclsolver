/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2012 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::PCG

Group
    grpLduMatrixSolvers

Description
    Preconditioned conjugate gradient solver for symmetric lduMatrices
    using a run-time selectable preconditioner.

SourceFiles
    amgcl.C

\*---------------------------------------------------------------------------*/

#ifndef AMGCL_H
#define AMGCL_H

#include "lduMatrix.H"
#include "fvMesh.H"
#include "amgcl.h"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                             Class PCG Declaration
\*---------------------------------------------------------------------------*/

class AMGCLSolver
:
    public lduMatrix::solver
{
public:
    typedef amgcl::backend::builtin<float> SBackend;
    typedef amgcl::backend::builtin<double> PBackend;

    struct CRS
    {
        std::vector<label> ptr;
        std::vector<label> col;
        std::vector<scalar> val;
        std::vector<scalar> rhs;
        std::vector<scalar> x;
        std::vector<label> diagIdx;
        std::vector<label> upperIdx;
        std::vector<label> lowerIdx;
        std::vector<std::vector<label>> interIdx;
        label nrows;
        label reuse;
        std::shared_ptr<amgcl::amg<PBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>> amg;
        std::shared_ptr<amgcl::solver::bicgstab<PBackend>> solver;

        CRS():ptr(0), col(0), val(0), rhs(0), x(0), diagIdx(0), upperIdx(0), lowerIdx(0), interIdx(0), nrows(0), reuse(0){}
    };

private:

    // Private Member Functions

        //- No copy construct
        AMGCLSolver(const AMGCLSolver&) = delete;

        void buildMatrix(const fvMesh&, CRS&) const;

        void updateMatrix(const fvMesh&, const solveScalarField&, CRS&) const;

        void solveParallel(CRS&, const scalar&, int&, double&) const;

        void solveSerial(CRS&, const scalar& , int&, double&) const;

        //- No copy assignment
        void operator=(const AMGCLSolver&) = delete;

    // Private Member
        static HashTable<CRS*> matrixCache_; 


public:

    //- Runtime type information
    TypeName("AMGCLSolver");


    // Constructors

        //- Construct from matrix components and solver controls
        AMGCLSolver
        (
            const word& fieldName,
            const lduMatrix& matrix,
            const FieldField<Field, scalar>& interfaceBouCoeffs,
            const FieldField<Field, scalar>& interfaceIntCoeffs,
            const lduInterfaceFieldPtrsList& interfaces,
            const dictionary& solverControls
        );


    //- Destructor
    virtual ~AMGCLSolver();


    // Member Functions

        //- Solve the matrix with this solver
        virtual solverPerformance scalarSolve
        (
            solveScalarField& psi,
            const solveScalarField& source,
            const direction cmpt=0
        ) const;

        //- Solve the matrix with this solver
        virtual solverPerformance solve
        (
            scalarField& psi,
            const scalarField& source,
            const direction cmpt=0
        ) const;
};

HashTable<AMGCLSolver::CRS*> AMGCLSolver::matrixCache_;
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //