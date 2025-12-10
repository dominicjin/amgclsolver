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
    // Info << "construct AMGCLSolver" << endl;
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
    solveScalarField res(psi.size());
    solveScalarField temp(psi.size());
    
    matrix_.Amul(Apsi, psi, interfaceBouCoeffs_, interfaces_, cmpt);
    res = source - Apsi;

    // of norm
    // solveScalar normFactor = this->normFactor(psi, source, Apsi, temp);
    // solveScalar initialResidual = gSumMag(res, matrix_.mesh().comm()) / normFactor;

    // norm2 
    solveScalar normFactor = Foam::sqrt(gSumSqr(source, matrix_.mesh().comm())) + solverPerformance::small_;
    solveScalar initialResidual = Foam::sqrt(gSumSqr(res, matrix_.mesh().comm())) / normFactor;
    
    solverPerf.initialResidual() = initialResidual;

    // debug initial abstol and normfactor
    if (lduMatrix::debug >= 2)
    {
        Info << "initial of_abstol = " << gSumMag(res, matrix_.mesh().comm())  << endl;
        Info << "of_normFactor = " << this->normFactor(psi, source, Apsi, temp) << endl;

        Info << "initial norm2_abstol = " << Foam::sqrt(gSumSqr(res, matrix_.mesh().comm())) << endl;
        Info << "norm2_normFactor = " << normFactor << endl;
    }

    const fvMesh& mesh = dynamicCast<const fvMesh>(matrix_.mesh().thisDb());

    // build matrix if matrix does not exist
    if (!matrixCache_.found(fieldName_))
    {
        matrixCache_.insert(fieldName_, new CRS());
        buildMatrix(mesh, *matrixCache_[fieldName_]);
    }

    // update matrix
    CRS& crs = *matrixCache_[fieldName_];
    updateMatrix(mesh, source, crs);

    forAll(psi, cellI) crs.x[cellI] = psi[cellI];
    int    iters;
    double error;

    // solve 
    if(Pstream::parRun()) 
    {
        solveParallel(crs, normFactor, iters, error);
    }
    else
    {
        solveSerial(crs, normFactor, iters, error);
    }

    forAll(psi, cellI) psi[cellI] = crs.x[cellI];

    // post process
    matrix_.Amul(Apsi, psi, interfaceBouCoeffs_, interfaces_, cmpt);
    res = source - Apsi;

    // of norm
    // solveScalar finalResidual = gSumMag(res, matrix_.mesh().comm()) / normFactor;

    // norm2
    solveScalar finalResidual = Foam::sqrt(gSumSqr(res, matrix_.mesh().comm()))  / normFactor;

    if (lduMatrix::debug >= 2)
    {
        Info << "Final of_abstol = " << gSumMag(res, matrix_.mesh().comm())  << endl;
        Info << "Final norm2_abstol = " << Foam::sqrt(gSumSqr(res, matrix_.mesh().comm())) << endl;
    }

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

void Foam::AMGCLSolver::buildMatrix
(
    const fvMesh& mesh, 
    CRS& crs
) const
{
    // prepare matrix coeff
    const scalarList& diag = matrix_.diag();
    const scalarList& upper = matrix_.upper();
    const scalarList& lower = matrix_.lower();
    const labelList& upperAddr = matrix_.lduAddr().upperAddr();
    const labelList& lowerAddr = matrix_.lduAddr().lowerAddr();
    label nnz = matrix_.diag().size() + matrix_.upper().size() + matrix_.lower().size();
    label nCells = mesh.nCells();

    // count eachRow nnz
    labelList eachRownnz(nCells, 0);
    forAll(mesh.cellCells(), cellI) eachRownnz[cellI] = mesh.cellCells()[cellI].size() + 1;
    
    // prepare globalIndex
    const globalIndex globalnumbering(nCells);
    labelList localCell(nCells);
    forAll(localCell, cellI)   localCell[cellI] = cellI;
    labelList globalCell(globalnumbering.toGlobal(localCell));

    // prepare interface commute send neigbour cell globalIndex
    const lduInterfacePtrsList& interfaces(mesh.interfaces());
    crs.interIdx.resize(interfaces.size());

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

    // initialize crs ptr, col, val, x
    crs.ptr.resize(nCells + 1);
    crs.ptr[0] = 0;
    for(int i=1; i < crs.ptr.size(); i++){
        crs.ptr[i] = crs.ptr[i-1] + eachRownnz[i-1];
    }
    crs.col.resize(nnz, -1);
    crs.val.resize(nnz, 0.0);
    crs.rhs.resize(nCells, 0.0);
    crs.x.resize(nCells, 0.0);
    crs.nrows = nCells;

    labelList eachRowLocation(nCells, 0);

    // diag
    forAll(diag, cellI){
        int location = crs.ptr[cellI] + eachRowLocation[cellI];
        crs.col[location] = globalCell[cellI];

        crs.diagIdx.push_back(location);
        eachRowLocation[cellI]++;
    }

    // upper
    forAll(upper, faceI){
        int r = lowerAddr[faceI];
        int c = globalCell[upperAddr[faceI]];
        int location = crs.ptr[r] + eachRowLocation[r];
        crs.col[location] = c;

        crs.upperIdx.push_back(location);
        eachRowLocation[r]++;
    }

    // lower
    forAll(lower, faceI){
        int r = upperAddr[faceI];
        int c = globalCell[lowerAddr[faceI]];
        int location = crs.ptr[r] + eachRowLocation[r];
        crs.col[location] = c;

        crs.lowerIdx.push_back(location);
        eachRowLocation[r]++;
    }

    if (UPstream::parRun())
    {
        UPstream::waitRequests();
    }

    // interface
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
                int location = crs.ptr[r] + eachRowLocation[r];
                crs.col[location] = globalCol;

                crs.interIdx[patchI].push_back(location);
                eachRowLocation[r]++;
            }
        }
    }
}

void Foam::AMGCLSolver::updateMatrix
(
    const fvMesh& mesh, 
    const solveScalarField& source,
    CRS& crs
) const
{
    const scalarList& diag = matrix_.diag();
    const scalarList& upper = matrix_.upper();
    const scalarList& lower = matrix_.lower();
    // diag upper diag rhs
    forAll(diag, cellI) crs.val[crs.diagIdx[cellI]] = diag[cellI];
    forAll(upper, faceI) crs.val[crs.upperIdx[faceI]] = upper[faceI];
    forAll(lower, faceI) crs.val[crs.lowerIdx[faceI]] = lower[faceI];
    forAll(source, cellI) crs.rhs[cellI] =  source[cellI];

    const lduInterfacePtrsList& interfaces(mesh.interfaces());
    forAll(interfaces, patchI){
        const lduInterface* intf = interfaces.set(patchI);
        if (intf){
            const labelList& faceCell = intf->faceCells();

            forAll(faceCell, faceI) crs.val[crs.interIdx[patchI][faceI]] = -interfaceBouCoeffs_[patchI][faceI];
        }
    }
}

void Foam::AMGCLSolver::solveParallel
(
    CRS& crs, 
    const scalar& normFactor, 
    int& iters, 
    double& error
) const
{
     amgcl::mpi::communicator world(MPI_COMM_WORLD);
        

    typedef amgcl::backend::builtin<float> SBackend;
    typedef amgcl::backend::builtin<double> PBackend;
    auto Acl = std::make_shared<amgcl::mpi::distributed_matrix<PBackend>>(world, std::tie(crs.nrows, crs.ptr, crs.col, crs.val));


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
    std::tie(iters, error) = solve(*Acl, crs.rhs, crs.x);
}

void Foam::AMGCLSolver::solveSerial
(
    CRS& crs, 
    const scalar& normFactor, 
    int& iters, 
    double& error
) const
{
    typedef amgcl::backend::builtin<float> SBackend;
    typedef amgcl::backend::builtin<double> PBackend;
    // typedef amgcl::make_solver<
    //         amgcl::amg<PBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0>,
    //         amgcl::solver::bicgstab<PBackend>> Solver;
    //  Solver::params prm;
    // prm.solver.abstol = tolerance_ * normFactor;
    // prm.solver.tol = relTol_;
    // prm.solver.maxiter = 1000; 
    // Solver solve(std::tie(crs.nrows, crs.ptr, crs.col, crs.val), prm);
    // std::tie(iters, error) = solve(crs.rhs, crs.x);

    typedef amgcl::solver::bicgstab<PBackend> IteratorSolver;
    typedef amgcl::amg<PBackend, amgcl::coarsening::smoothed_aggregation, amgcl::relaxation::spai0> AMG;

    label updateFreq = controlDict_.getOrDefault<label>("updateFreq", 0);

    bool needUpdate = false;
    if (!crs.amg || crs.reuse >= updateFreq) 
    {
        needUpdate = true;   
        crs.reuse = 0;
    }
    else{
        crs.reuse++;
    }

    if (needUpdate)
    {   
        if (lduMatrix::debug >= 1) Info << "update Amg" << endl;
        crs.amg = std::make_shared<AMG>(std::tie(crs.nrows, crs.ptr, crs.col, crs.val));
    }

    if (!crs.solver)
    {
        IteratorSolver::params prm;
        prm.tol = relTol_;
        prm.maxiter = 1000; 

        crs.solver  = std::make_shared<IteratorSolver>(crs.nrows, prm);
    }

    // IteratorSolver::params prm;

    (*crs.solver).prm.abstol = tolerance_ * normFactor;
    std::tie(iters, error) = (*crs.solver)(std::tie(crs.nrows, crs.ptr, crs.col, crs.val), *crs.amg, crs.rhs, crs.x);

    // IteratorSolver solver(crs.nrows, prm);
    // std::tie(iters, error) = solver(std::tie(crs.nrows, crs.ptr, crs.col, crs.val), crs.amg, crs.rhs, crs.x);


}


Foam::AMGCLSolver::~AMGCLSolver()
{


}
// ************************************************************************* //
