#ifndef fv_myNewBuoyancyTurbSource_H
#define fv_myNewBuoyancyTurbSource_H

#include "cellSetOption.H"
#include "turbulentTransportModel.H"
#include "gravityMeshObject.H"
#include "volFieldsFwd.H"

namespace Foam
{
namespace fv
{

class myNewBuoyancyTurbSource
:
    public fv::cellSetOption
{
    Switch isEpsilon_;
    const word rhoName_;

    dimensionedScalar Cmu_;
    dimensionedScalar C1_;
    dimensionedScalar C2_;

    const dimensionedVector g_;
    volScalarField B_;

    void calcB();

    tmp<volScalarField::Internal> calcC3
    (
        const volScalarField::Internal& k,
        const volScalarField::Internal& epsilon,
        const volScalarField::Internal& G
    ) const;

    template<class AlphaFieldType, class RhoFieldType>
    void myNewBuoyancyTurbSourceEpsilon
    (
        const AlphaFieldType& alpha,
        const RhoFieldType& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    ) const;

    template<class AlphaFieldType, class RhoFieldType>
    void myNewBuoyancyTurbSourceK
    (
        const AlphaFieldType& alpha,
        const RhoFieldType& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    ) const;

public:

    TypeName("myNewBuoyancyTurbSource");

    myNewBuoyancyTurbSource
    (
        const word& sourceName,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    myNewBuoyancyTurbSource(const myNewBuoyancyTurbSource&) = delete;
    void operator=(const myNewBuoyancyTurbSource&) = delete;

    virtual void addSup
    (
        fvMatrix<scalar>& eqn,
        const label fieldi
    );

    virtual void addSup
    (
        const volScalarField& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    );

    virtual void addSup
    (
        const volScalarField& alpha,
        const volScalarField& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    );

    virtual bool read(const dictionary& dict)
    {
        return true;
    }
};

} // End namespace fv
} // End namespace Foam

#ifdef NoRepository
    #include "myNewBuoyancyTurbSourceTemplates.C"
#endif

#endif
