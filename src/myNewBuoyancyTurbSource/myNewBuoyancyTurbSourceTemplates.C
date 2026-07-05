#include "myNewBuoyancyTurbSource.H"
#include "volFields.H"

template<class AlphaFieldType, class RhoFieldType>
void Foam::fv::myNewBuoyancyTurbSource::myNewBuoyancyTurbSourceEpsilon
(
    const AlphaFieldType& alpha,
    const RhoFieldType& rho,
    fvMatrix<scalar>& eqn,
    const label fieldi
) const
{
    const auto* turbPtr =
        mesh_.findObject<turbulenceModel>
        (
            turbulenceModel::propertiesName
        );

    const tmp<volScalarField> tk(turbPtr->k());
    const volScalarField& k = tk();

    const tmp<volScalarField> tepsilon(turbPtr->epsilon());
    const volScalarField& epsilon = tepsilon();

    const volScalarField::Internal& GbyNu =
        mesh_.lookupObjectRef<volScalarField::Internal>
        (
            IOobject::scopedName(turbPtr->type(), "GbyNu")
        );

    const volScalarField::Internal G
    (
        GbyNu*Cmu_*sqr(k())/epsilon()
    );

    eqn +=
        fvm::Sp
        (
            alpha()*rho()*calcC3(k(), epsilon(), G)*B_/k(),
            epsilon
        );
}

template<class AlphaFieldType, class RhoFieldType>
void Foam::fv::myNewBuoyancyTurbSource::myNewBuoyancyTurbSourceK
(
    const AlphaFieldType& alpha,
    const RhoFieldType& rho,
    fvMatrix<scalar>& eqn,
    const label fieldi
) const
{
    const auto* turbPtr =
        mesh_.findObject<turbulenceModel>
        (
            turbulenceModel::propertiesName
        );

    const tmp<volScalarField> tk(turbPtr->k());
    const volScalarField& k = tk();

    eqn += fvm::Sp(alpha()*rho()*B_/k(), k);
}
