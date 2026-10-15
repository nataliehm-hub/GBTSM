#ifndef fv_gbtsm_H
#define fv_gbtsm_H

#include "cellSetOption.H"
#include "turbulentTransportModel.H"
#include "gravityMeshObject.H"
#include "volFieldsFwd.H"

namespace Foam
{
namespace fv
{

class gbtsm
:
    public fv::cellSetOption
{
    Switch isEpsilon_;
    const word rhoName_;

    // Thermal expansion coefficient [1/K]
    const dimensionedScalar beta_;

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
    void gbtsmEpsilon
    (
        const AlphaFieldType& alpha,
        const RhoFieldType& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    ) const;

    template<class AlphaFieldType, class RhoFieldType>
    void gbtsmK
    (
        const AlphaFieldType& alpha,
        const RhoFieldType& rho,
        fvMatrix<scalar>& eqn,
        const label fieldi
    ) const;

public:

    TypeName("gbtsm");

    gbtsm
    (
        const word& sourceName,
        const word& modelType,
        const dictionary& dict,
        const fvMesh& mesh
    );

    gbtsm(const gbtsm&) = delete;
    void operator=(const gbtsm&) = delete;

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
    #include "gbtsmTemplates.C"
#endif

#endif
