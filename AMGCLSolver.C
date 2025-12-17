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
    solverPerformance solverPerf
    (
        typeName,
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

    // get fvMesh entry
    const fvMesh& mesh = dynamicCast<const fvMesh>(matrix_.mesh().thisDb());


    // build matrix if matrix does not exist
    if (!matrixCache_.found(fieldName_))
    {
        matrixCache_.insert(fieldName_, new CRS());
        buildMatrix(mesh, *matrixCache_[fieldName_]);

        if (Pstream::parRun())  setMPIAmgclParams(*matrixCache_[fieldName_]);
        else setAmgclParams(*matrixCache_[fieldName_]);
    }

    // update matrix
    CRS& crs = *matrixCache_[fieldName_];
    updateMatrix(mesh, source, crs);

    // copy x
    forAll(psi, cellI) crs.x[cellI] = psi[cellI];
    int    iters;
    double error;

    // solve 
    if(Pstream::parRun()) 
    {
        updateMPIAmgclParams(crs, normFactor);
        solveParallel(crs, iters, error);
    }
    else
    {
        updateAmgclParams(crs, normFactor);
        solveSerial(crs, iters, error);
    }

    // copy psi
    forAll(psi, cellI) psi[cellI] = crs.x[cellI];

    // post process
    matrix_.Amul(Apsi, psi, interfaceBouCoeffs_, interfaces_, cmpt);
    res = source - Apsi;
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
    int& iters, 
    double& error
) const
{
    // comm() set
    amgcl::mpi::communicator world(MPI_COMM_WORLD);

    // build matrix
    auto Acl = std::make_shared<Distributed_DMatrix>(world, std::tie(crs.nrows, crs.ptr, crs.col, crs.val));

    // build or update AMG
    if (needUpdateMatrixCoeffs(crs))
    {   
        if (lduMatrix::debug >= 2) Info << "building Amg" << endl;

        crs.mpi_solver = std::make_shared<MPI_Solver>(world, Acl, crs.mpi_prm);

        if (lduMatrix::debug >= 2){
            if (Pstream::myProcNo() == 0) std::cout << *crs.mpi_solver << std::endl; 
        }
    }
    else{
        if(lduMatrix::debug >= 2) Info << "updating amg" << endl;

        // currently DBackend both for precond and solver
        (*crs.mpi_solver).precond().rebuild(Acl);
    }

    // solve
    std::tie(iters, error) = (*crs.mpi_solver)(*Acl, crs.rhs, crs.x);
}

void Foam::AMGCLSolver::solveSerial
(
    CRS& crs, 
    int& iters, 
    double& error
) const
{
    auto Acl = std::tie(crs.nrows, crs.ptr, crs.col, crs.val);

    if (needUpdateMatrixCoeffs(crs))
    {   
        if (lduMatrix::debug >= 2) Info << "updating Amg" << endl;
 
        // build AMG
        crs.solver = std::make_shared<Solver>(Acl, crs.prm);
        std::cout << *crs.solver << std::endl; 
    }
    else{
        if(lduMatrix::debug >= 2) Info << "reusing amg" << endl;

        (*crs.solver).precond().rebuild(Acl);
    }

    // solve
    std::tie(iters, error) = (*crs.solver)(Acl, crs.rhs, crs.x);
}

void Foam::AMGCLSolver::setAmgclParams(
    CRS& crs
) const
{  
    Solver::params& prm = crs.prm;

    // 从controlDict读取参数，使用默认值
    prm.precond.coarse_enough = controlDict_.getOrDefault<unsigned>("coarse_enough", 500);
    prm.precond.allow_rebuild = controlDict_.getOrDefault<bool>("allowRebuild", true);

    // 粗化方法
    word coarseningType = controlDict_.getOrDefault<word>("coarsening", "smoothed_aggregation");
    if (coarseningType == "aggregation")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::coarsening::aggregation);
    }
    else if (coarseningType == "smoothed_aggregation")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::coarsening::smoothed_aggregation);
    }
    else if (coarseningType == "smoothed_aggr_emin")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::coarsening::smoothed_aggr_emin);
    }
    else if (coarseningType == "ruge_stuben")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::coarsening::ruge_stuben);
    }
    else
    {
        WarningInFunction
            << "Unknown coarsening type: " << coarseningType 
            << ", using default: smoothed_aggregation" << endl;
        prm.precond.coarsening.put("type", amgcl::runtime::coarsening::smoothed_aggregation);
    }
    
    // 松弛/平滑方法
    word relaxationType = controlDict_.getOrDefault<word>("relaxation", "spai0");
    if (relaxationType == "spai0")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai0);
    }
    else if (relaxationType == "ilu0")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::ilu0);
    }
    else if (relaxationType == "chebyshev")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::chebyshev);
    }
    else if (relaxationType == "gauss_seidel")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::gauss_seidel);
    }
    else if (relaxationType == "spai1")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai1);
    }
    else
    {
        WarningInFunction
            << "Unknown relaxation type: " << relaxationType 
            << ", using default: spai0" << endl;
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai0);
    }
    
    
    // 求解器类型
    word solverType = controlDict_.getOrDefault<word>("amgclSolver", "bicgstab");
    if (solverType == "bicgstab")
    {
        prm.solver.put("type", amgcl::runtime::solver::bicgstab);
    }
    else if (solverType == "cg")
    {
        prm.solver.put("type", amgcl::runtime::solver::cg);
    }
    else if (solverType == "gmres")
    {
        prm.solver.put("type", amgcl::runtime::solver::gmres);
        label m = controlDict_.getOrDefault<label>("amgclGMRESM", 30);
        prm.solver.put("M", m);
    }
    else if (solverType == "lgmres")
    {
        prm.solver.put("type", amgcl::runtime::solver::lgmres);
    }
    else
    {
        WarningInFunction
            << "Unknown solver type: " << solverType 
            << ", using default: bicgstab" << endl;
        prm.solver.put("type", amgcl::runtime::solver::bicgstab);
    }

     // 求解器参数
    scalar relTol = relTol_;
    label maxIter = controlDict_.getOrDefault<label>("maxIter", 1000);
    
    prm.solver.put("tol", static_cast<double>(relTol));
    prm.solver.put("maxiter", maxIter);

        // 输出详细的参数设置（调试级别）
    if (lduMatrix::debug >= 3)
    {
        Info << "AMGCL Parameters:" << endl;
        Info << "  Coarse enough: " << prm.precond.coarse_enough << endl;
        Info << "  Coarsening: " << coarseningType << endl;
        Info << "  Relaxation: " << relaxationType << endl;
        Info << "  Solver: " << solverType << endl;
        Info << "  Relative tolerance: " << relTol << endl;
        Info << "  Max iterations: " << maxIter << endl;
    }
}

void Foam::AMGCLSolver::updateAmgclParams(
    CRS& crs,
    const scalar& normFactor
) const
{
    scalar absTol = tolerance_ * normFactor;
    crs.prm.solver.put("abstol", static_cast<double>(absTol));

    if (lduMatrix::debug >=3 ){
        Info << "  Absolute tolerance: " << absTol << endl;
    }
}

void Foam::AMGCLSolver::setMPIAmgclParams(
    CRS& crs
) const
{
    MPI_Solver::params& prm = crs.mpi_prm;

    // 从controlDict读取参数，使用默认值
    prm.precond.coarse_enough = controlDict_.getOrDefault<unsigned>("coarse_enough", 500);
    prm.precond.allow_rebuild = controlDict_.getOrDefault<bool>("allowRebuild", true);
    
    // 粗化方法
    word coarseningType = controlDict_.getOrDefault<word>("coarsening", "smoothed_aggregation");
    if (coarseningType == "aggregation")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::mpi::coarsening::aggregation);
    }
    else if (coarseningType == "smoothed_aggregation")
    {
        prm.precond.coarsening.put("type", amgcl::runtime::mpi::coarsening::smoothed_aggregation);
    }
    else
    {
        WarningInFunction
            << "Unknown coarsening type: " << coarseningType 
            << ", using default: smoothed_aggregation" << endl;
        prm.precond.coarsening.put("type", amgcl::runtime::mpi::coarsening::smoothed_aggregation);
    }
    
    // 松弛/平滑方法
    word relaxationType = controlDict_.getOrDefault<word>("relaxation", "spai0");
    if (relaxationType == "spai0")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai0);
    }
    else if (relaxationType == "ilu0")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::ilu0);
    }
    else if (relaxationType == "chebyshev")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::chebyshev);
    }
    else if (relaxationType == "gauss_seidel")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::gauss_seidel);
    }
    else if (relaxationType == "spai1")
    {
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai1);
    }
    else
    {
        WarningInFunction
            << "Unknown relaxation type: " << relaxationType 
            << ", using default: spai0" << endl;
        prm.precond.relax.put("type", amgcl::runtime::relaxation::spai0);
    }
    
    
    // 求解器类型
    word solverType = controlDict_.getOrDefault<word>("amgclSolver", "bicgstab");
    if (solverType == "bicgstab")
    {
        prm.solver.put("type", amgcl::runtime::solver::bicgstab);
    }
    else if (solverType == "cg")
    {
        prm.solver.put("type", amgcl::runtime::solver::cg);
    }
    else if (solverType == "gmres")
    {
        prm.solver.put("type", amgcl::runtime::solver::gmres);
        label m = controlDict_.getOrDefault<label>("amgclGMRESM", 30);
        prm.solver.put("M", m);
    }
    else if (solverType == "lgmres")
    {
        prm.solver.put("type", amgcl::runtime::solver::lgmres);
    }
    else
    {
        WarningInFunction
            << "Unknown solver type: " << solverType 
            << ", using default: bicgstab" << endl;
        prm.solver.put("type", amgcl::runtime::solver::bicgstab);
    }

     // 求解器参数
    scalar relTol = relTol_;
    label maxIter = controlDict_.getOrDefault<label>("maxIter", 1000);
    
    prm.solver.put("tol", static_cast<double>(relTol));
    prm.solver.put("maxiter", maxIter);

        // 输出详细的参数设置（调试级别）
    if (lduMatrix::debug >= 3)
    {
        Info << "AMGCL Parameters:" << endl;
        Info << "  Coarse enough: " << prm.precond.coarse_enough << endl;
        Info << "  Coarsening: " << coarseningType << endl;
        Info << "  Relaxation: " << relaxationType << endl;
        Info << "  Solver: " << solverType << endl;
        Info << "  Relative tolerance: " << relTol << endl;
        Info << "  Max iterations: " << maxIter << endl;
    }
}

void Foam::AMGCLSolver::updateMPIAmgclParams(
    CRS& crs,
    const scalar& normFactor
) const
{
    scalar absTol = tolerance_ * normFactor;
    crs.mpi_prm.solver.put("abstol", static_cast<double>(absTol));

    if (lduMatrix::debug >=3 ){
        Info << "  Absolute tolerance: " << absTol << endl;
    }
}

bool Foam::AMGCLSolver::needUpdateMatrixCoeffs(
    CRS& crs
) const
{
    label updateFreq = controlDict_.getOrDefault<label>("updateFreq", 1);

    if ((!crs.solver && !crs.mpi_solver)|| crs.reuse >= updateFreq){
        crs.reuse = 1;
        return true;
    }
    else{
        crs.reuse += 1;
        return false;
    }
}

Foam::AMGCLSolver::~AMGCLSolver()
{
}
// ************************************************************************* //
