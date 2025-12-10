/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

\*---------------------------------------------------------------------------*/

#include "AMGCLSolver.H"
#include "PrecisionAdaptor.H"
#include "fvMesh.H"
#include "globalIndex.H"
#include "emptyPolyPatch.H"
#include "scalar.H"
#include "amgcl.h"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(AMGCLSolver, 0);

      lduMatrix::solver::addasymMatrixConstructorToTable<AMGCLSolver>
        addAMGCLAsymMatrixConstructorToTable_;

      lduMatrix::solver::addsymMatrixConstructorToTable<AMGCLSolver>
        addAMGCLSymMatrixConstructorToTable_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::AMGCLSolver::AMGCLSolver
(
    const word& fieldName,
    const lduMatrix& matrix,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const FieldField<Field, scalar>& interfaceIntCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
:
    lduMatrix::solver
    (
        fieldName,
        matrix,
        interfaceBouCoeffs,
        interfaceIntCoeffs,
        interfaces,
        solverControls
    )
{
    Info << "construct AMGCLSolver" << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::solverPerformance Foam::AMGCLSolver::scalarSolve
(
    solveScalarField& psi,
    const solveScalarField& source,
    const direction cmpt
) const
{
    // --- Setup class containing solver performance data
    solverPerformance solverPerf
    (
        lduMatrix::preconditioner::getName(controlDict_) + typeName,
        fieldName_
    );

    solveScalarField Apsi(psi.size());
    solveScalarField temp(psi.size());
    
    matrix_.Amul(Apsi, psi, interfaceBouCoeffs_, interfaces_, cmpt);
    temp = source - Apsi;
    
    scalar norm2_tol = 0;
    forAll(temp, cellI) norm2_tol += temp[cellI] * temp[cellI];
    Info << "initial norm2_abstol = " << Foam::sqrt(norm2_tol) << endl;

    solveScalar normFactor = this->normFactor(psi, source, Apsi, temp);
    solveScalar initialResidual = gSumMag(temp, matrix_.mesh().comm()) / normFactor;
    Info << "initial of_abstol = " << gSumMag(temp, matrix_.mesh().comm())  << endl;
    Info << "normFactor = " << normFactor << endl;
    solverPerf.initialResidual() = initialResidual;


    // Info << "fieldName = " << fieldName_ << endl;
    const fvMesh& mesh = dynamicCast<const fvMesh>(matrix_.mesh().thisDb());
    const scalarList& diag = matrix_.diag();
    const scalarList& upper = matrix_.upper();
    const scalarList& lower = matrix_.lower();
    const labelList& upperAddr = matrix_.lduAddr().upperAddr();
    const labelList& lowerAddr = matrix_.lduAddr().lowerAddr();
    std::vector<scalar> val, rhs;
    labelList eachRownnz(mesh.nCells(), 0);
    forAll(mesh.cellCells(), cellI) eachRownnz[cellI] = mesh.cellCells()[cellI].size() + 1;
    const globalIndex globalnumbering(mesh.nCells());
    labelList localCell(mesh.nCells());
    forAll(localCell, cellI)   localCell[cellI] = cellI;
    labelList globalCell(globalnumbering.toGlobal(localCell));
    int nnz = matrix_.diag().size() + matrix_.upper().size() + matrix_.lower().size();
    val.resize(nnz, 0.0);
    rhs.resize(mesh.nCells());

    if (NotBuild){
        // prof.tic("build ldu2csr");
        NotBuild = false;
        // count nnz
        const lduInterfacePtrsList& interfaces(mesh.interfaces());

        forAll(interfaces, patchI){
            const lduInterface* intf = interfaces.set(patchI);
            if (intf){
                const labelList& faceCell = intf->faceCells();
                nnz += faceCell.size();
                forAll(faceCell, faceI) eachRownnz[faceCell[faceI]] += 1;

                interfaces[patchI].initInternalFieldTransfer(
                    Pstream::commsTypes::nonBlocking,
                    globalCell
                );
            }
        }
    
        // // init csr
        ptr.resize(mesh.nCells() + 1);
        ptr[0] = 0;
        for(int i=1; i<ptr.size(); i++){
            ptr[i] = ptr[i-1] + eachRownnz[i-1];
        }
        col.resize(nnz, -1);

    

        labelList eachRowLocation(mesh.nCells(), 0);

        // diag
        forAll(diag, cellI){
            int location = ptr[cellI] + eachRowLocation[cellI];
            col[location] = globalCell[cellI];
            eachRowLocation[cellI]++;
        }

        // upper
        forAll(upper, faceI){
            int r = lowerAddr[faceI];
            int c = globalCell[upperAddr[faceI]];
            int location = ptr[r] + eachRowLocation[r];
            col[location] = c;
            eachRowLocation[r]++;
        }

        // lower
        forAll(lower, faceI){
            int r = upperAddr[faceI];
            int c = globalCell[lowerAddr[faceI]];
            int location = ptr[r] + eachRowLocation[r];
            col[location] = c;
            eachRowLocation[r]++;
        }

        if (UPstream::parRun())
        {
            UPstream::waitRequests();
        }

        // off processor
        forAll(interfaces, patchI)
        {
            if (interfaces.set(patchI)){
                labelList neighCell(
                    interfaces[patchI].internalFieldTransfer
                    (
                        Pstream::commsTypes::nonBlocking,
                        globalCell
                    )
                );
            
                const labelList& faceCells = matrix_.lduAddr().patchAddr(patchI);
                forAll(faceCells, faceI){
                    label globalCol = neighCell[faceI];
                    label r = faceCells[faceI];
                    int location = ptr[r] + eachRowLocation[r];
                    col[location] = globalCol;
                    eachRowLocation[r]++;
                }
            }
        }
        // prof.toc("build ldu2csr");
    }


    // prof.tic("update ldu2csr");
    // update matrix
    {
        labelList eachRowLocation(mesh.nCells(), 0);
        forAll(rhs, cellI) rhs[cellI] =  source[cellI];

        // diag
        forAll(diag, cellI){
            int location = ptr[cellI] + eachRowLocation[cellI];
            val[location] = diag[cellI];
            eachRowLocation[cellI]++;
        }

        // upper
        forAll(upper, faceI){
            int r = lowerAddr[faceI];
            int c = globalCell[upperAddr[faceI]];
            int location = ptr[r] + eachRowLocation[r];
            val[location] = upper[faceI];
            eachRowLocation[r]++;
        }

        // lower
        forAll(lower, faceI){
            int r = upperAddr[faceI];
            int c = globalCell[lowerAddr[faceI]];
            int location = ptr[r] + eachRowLocation[r];
            val[location] = lower[faceI];
            eachRowLocation[r]++;
        }

        const lduInterfacePtrsList& interfaces(mesh.interfaces());
        forAll(interfaces, patchI){
            const lduInterface* intf = interfaces.set(patchI);
            if (intf){
                const labelList& faceCell = intf->faceCells();
                interfaces[patchI].initInternalFieldTransfer(
                    Pstream::commsTypes::nonBlocking,
                    globalCell
                );
            }
        }

        // off processor
        if (UPstream::parRun()) UPstream::waitRequests();
        forAll(interfaces, patchI)
        {
            const lduInterface* intf = interfaces.set(patchI);
            if (intf){
                const labelList& faceCells = intf->faceCells();
                interfaces[patchI].internalFieldTransfer(
                    Pstream::commsTypes::nonBlocking,
                    globalCell
                );

                forAll(faceCells, faceI){
                    label r = faceCells[faceI];
                    int location = ptr[r] + eachRowLocation[r];
                    val[location] = -interfaceBouCoeffs_[patchI][faceI];
                    eachRowLocation[r]++;
                }
            }
            // else{
            //     const polyPatch& patch = mesh.boundaryMesh()[patchI];
            //     const labelList& faceCells = patch.faceCells();
            //     if (isA<emptyPolyPatch>(patch)) continue;
            //     forAll(faceCells, faceI){
            //         label cell = faceCells[faceI];
            //         // val[ptr[cell]] += matrix_.internalCoeffs()[patchI][faceI];
            //         rhs[cell] += interfaceBouCoeffs_[patchI][faceI];
            //     }
            // }
        }

        // add  internal coeff
        // forAll(mesh.boundaryMesh(), patchI){
        //     const polyPatch& patch = mesh.boundaryMesh()[patchI];
        //     if (isA<emptyPolyPatch>(patch)) continue;

        //     const labelList& faceCells = patch.faceCells();
        //     forAll(faceCells, faceI){
        //         label cell = faceCells[faceI];
        //         val[ptr[cell]] += interfaceIntCoeffs_[patchI][faceI];
        //     }
        // }
    }

    int n = mesh.nCells();
    int    iters;
    double error;
    if(Pstream::parRun())
    {
        amgcl::mpi::communicator world(MPI_COMM_WORLD);
        

        typedef amgcl::backend::builtin<float> SBackend;
        typedef amgcl::backend::builtin<double> PBackend;
        auto Acl = std::make_shared<amgcl::mpi::distributed_matrix<PBackend>>(world, std::tie(n, ptr, col, val));


        typedef amgcl::mpi::make_solver<
            amgcl::mpi::amg<
                SBackend,
                amgcl::mpi::coarsening::smoothed_aggregation<SBackend>,
                amgcl::mpi::relaxation::spai0<SBackend>
                >,
            amgcl::mpi::solver::bicgstab<PBackend>
        > Solver;

        Solver::params prm;
    
        prm.solver.maxiter = 1000;   // 最大迭代次数
        prm.solver.abstol = tolerance_ * normFactor;
        prm.solver.tol = relTol_;
        Solver solve(world, Acl, prm);  
        std::vector<scalar> x(n, 0.0);  
        forAll(psi, cellI) x[cellI] = psi[cellI];

        std::tie(iters, error) = solve(*Acl, rhs, x);
        forAll(psi, cellI) psi[cellI] = x[cellI];

        Info << "iters = " << iters << " , error = " << error << endl;
    }
    else
    {
        typedef amgcl::backend::builtin<float> SBackend;
        typedef amgcl::backend::builtin<double> PBackend;
        typedef amgcl::make_solver<
                amgcl::amg<PBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>,
                amgcl::solver::bicgstab<PBackend>> Solver;

        Solver::params prm;
        prm.solver.abstol = tolerance_ * normFactor;
        prm.solver.tol = relTol_;

    
        prm.solver.maxiter = 1000; 

        std::vector<scalar> x(n, 0.0);  
        forAll(psi, cellI) x[cellI] = psi[cellI];

        Solver solve(std::tie(n, ptr, col, val), prm);
        std::tie(iters, error) = solve(rhs, x);
        forAll(psi, cellI) psi[cellI] = x[cellI];
        
    }

    
    matrix_.Amul(Apsi, psi, interfaceBouCoeffs_, interfaces_, cmpt);
    temp = source - Apsi;
    solveScalar finalResidual = gSumMag(temp, matrix_.mesh().comm()) / normFactor;
    Info << "Final of_abstol = " << gSumMag(temp, matrix_.mesh().comm())  << endl;
    norm2_tol = 0;
    forAll(temp, cellI) norm2_tol += temp[cellI] * temp[cellI];
    Info << "Final norm2_abstol = " << Foam::sqrt(norm2_tol) << endl;


    solverPerf.finalResidual() = finalResidual;
    solverPerf.nIterations() = iters;

    return solverPerf;
}



Foam::solverPerformance Foam::AMGCLSolver::solve
(
    scalarField& psi_s,
    const scalarField& source,
    const direction cmpt
) const
{
    PrecisionAdaptor<solveScalar, scalar> tpsi(psi_s);
    return scalarSolve
    (
        tpsi.ref(),
        ConstPrecisionAdaptor<solveScalar, scalar>(source)(),
        cmpt
    );
}

void Foam::AMGCLSolver::buildMatrix()
{

}
// ************************************************************************* //
