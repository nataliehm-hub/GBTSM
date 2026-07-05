#include "myNewBuoyancyTurbSource.H"
#include "addToRunTimeSelectionTable.H"
#include "turbulenceModel.H"
#include "PstreamReduceOps.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(myNewBuoyancyTurbSource, 0);
    addToRunTimeSelectionTable(option, myNewBuoyancyTurbSource, dictionary);
}
}

void Foam::fv::myNewBuoyancyTurbSource::calcB()
{
    const volScalarField& T = mesh_.lookupObjectRef<volScalarField>("T");
    const volScalarField& nut = mesh_.lookupObjectRef<volScalarField>("nut");

    const dimensionedScalar Cp
    (
        "Cp",
        dimEnergy/dimMass/dimTemperature,
        coeffs_.getOrDefault<scalar>("Cp", 1006.43)
    );

    const dimensionedScalar Prt
    (
        "Prt",
        dimless,
        coeffs_.getOrDefault<scalar>("Prt", 0.85)
    );

    B_ = beta_*(nut/Prt.value())*((fvc::grad(T) - (g_/Cp)) & g_);
    B_.correctBoundaryConditions();

    if (mesh_.time().outputTime())
    {
        B_.write();
    }
}

Foam::tmp<Foam::volScalarField::Internal>
Foam::fv::myNewBuoyancyTurbSource::calcC3
(
    const volScalarField::Internal& k,
    const volScalarField::Internal& epsilon,
    const volScalarField::Internal& G
) const
{
    (void)k;
    (void)epsilon;
    (void)G;

    const volScalarField& T = mesh_.lookupObjectRef<volScalarField>("T");
    const volVectorField& U = mesh_.lookupObjectRef<volVectorField>("U");
    const volScalarField& nut = mesh_.lookupObjectRef<volScalarField>("nut");

    const dimensionedScalar kappa
    (
        "kappa",
        dimless,
        coeffs_.getOrDefault<scalar>("kappa", 0.4186)
    );

    const dimensionedScalar Tref
    (
        "Tref",
        dimTemperature,
        coeffs_.get<scalar>("Tref")
    );

    const dimensionedScalar epsGb
    (
        "epsGb",
        B_.dimensions(),
        coeffs_.getOrDefault<scalar>("epsGb", VSMALL)
    );

    const dimensionedScalar epsU
    (
        "epsU",
        sqr(U.dimensions()),
        coeffs_.getOrDefault<scalar>("epsU", VSMALL)
    );

    const scalar A = coeffs_.get<scalar>("A");
    const scalar Bdelta = coeffs_.get<scalar>("Bdelta");
    const scalar exponentP = coeffs_.get<scalar>("P");
    const scalar alpha = (C1_.value() - C2_.value())/C1_.value();

    const volScalarField gradT = fvc::grad(T) & (g_/mag(g_));

    tmp<volScalarField> tUstar =
        sqrt
        (
            max
            (
                nut*sqrt(2.0*magSqr(symm(fvc::grad(U)))),
                epsU
            )
        );

    tmp<volScalarField> tAbsGb = sqrt(sqr(B_));
    tAbsGb.ref() = max(tAbsGb(), epsGb);

    tmp<volScalarField> tSgnGb = B_/tAbsGb();

    tmp<volScalarField> tLo =
        -
        (
            pow3(tUstar())/(kappa*tAbsGb())
        )
       *tSgnGb();

    const volScalarField::Internal delta
    (
        (
            gradT*(mag(tLo())/Tref)
        )()
    );

    if (coeffs_.getOrDefault<Switch>("writeDiagnostics", false))
    {
        fvMesh& meshNC = const_cast<fvMesh&>(mesh_);

        volScalarField* LoPtr = meshNC.getObjectPtr<volScalarField>("ObukhovLength");

        if (!LoPtr)
        {
            LoPtr = new volScalarField
            (
                IOobject
                (
                    "ObukhovLength",
                    meshNC.time().timeName(),
                    meshNC,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::REGISTER
                ),
                meshNC,
                dimLength,
                fvPatchFieldBase::zeroGradientType()
            );
            LoPtr->store();
        }

        *LoPtr = tLo();

        volScalarField* UstarPtr = meshNC.getObjectPtr<volScalarField>("Ustar");

        if (!UstarPtr)
        {
            UstarPtr = new volScalarField
            (
                IOobject
                (
                    "Ustar",
                    meshNC.time().timeName(),
                    meshNC,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    IOobject::REGISTER
                ),
                meshNC,
                dimVelocity,
                fvPatchFieldBase::zeroGradientType()
            );
            UstarPtr->store();
        }

        *UstarPtr = tUstar();

        if (coeffs_.getOrDefault<Switch>("writeNow", true))
        {
            LoPtr->write();
            UstarPtr->write();
        }
    }

    return
        alpha*A*pow
        (
            mag(tanh(Bdelta*delta)),
            exponentP
        );
}

Foam::fv::myNewBuoyancyTurbSource::myNewBuoyancyTurbSource
(
    const word& sourceName,
    const word& modelType,
    const dictionary& dict,
    const fvMesh& mesh
)
:
    fv::cellSetOption(sourceName, modelType, dict, mesh),
    isEpsilon_(false),
    rhoName_(coeffs_.getOrDefault<word>("rho", "rho")),
    Cmu_(Zero),
    C1_(Zero),
    C2_(Zero),
    g_
    (
        "g",
        dimLength/sqr(dimTime),
        meshObjects::gravity::New(mesh_.time()).value()
    ),
    B_
    (
        IOobject
        (
            "B",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(sqr(dimLength)/pow3(dimTime), Zero)
    )
{
    const auto* turbPtr =
        mesh_.findObject<turbulenceModel>
        (
            turbulenceModel::propertiesName
        );

    if (!turbPtr)
    {
        FatalErrorInFunction
            << "Unable to find a turbulence model."
            << abort(FatalError);
    }

    fieldNames_.resize(2);

    tmp<volScalarField> tepsilon = turbPtr->epsilon();

    if (tepsilon.is_reference())
    {
        isEpsilon_ = true;
        fieldNames_[0] = tepsilon().name();

        const dictionary& turbDict = turbPtr->coeffDict();

        Cmu_.read("Cmu", turbDict);
        C1_.read("C1", turbDict);
        C2_.read("C2", turbDict);
    }
    else
    {
        FatalErrorInFunction
            << "Needs epsilon field."
            << abort(FatalError);
    }

    fieldNames_[1] = turbPtr->k()().name();

    fv::option::resetApplied();

    Log << "    Applying myNewBuoyancyTurbSource to: "
        << fieldNames_[0] << " and " << fieldNames_[1]
        << endl;
}

void Foam::fv::myNewBuoyancyTurbSource::addSup
(
    fvMatrix<scalar>& eqn,
    const label fieldi
)
{
    if (fieldi == 1)
    {
        myNewBuoyancyTurbSourceK
        (
            geometricOneField(),
            geometricOneField(),
            eqn,
            fieldi
        );
        return;
    }

    calcB();

    if (isEpsilon_)
    {
        myNewBuoyancyTurbSourceEpsilon
        (
            geometricOneField(),
            geometricOneField(),
            eqn,
            fieldi
        );
    }
}

void Foam::fv::myNewBuoyancyTurbSource::addSup
(
    const volScalarField& rho,
    fvMatrix<scalar>& eqn,
    const label fieldi
)
{
    if (fieldi == 1)
    {
        myNewBuoyancyTurbSourceK
        (
            geometricOneField(),
            rho,
            eqn,
            fieldi
        );
        return;
    }

    calcB();

    if (isEpsilon_)
    {
        myNewBuoyancyTurbSourceEpsilon
        (
            geometricOneField(),
            rho,
            eqn,
            fieldi
        );
    }
}

void Foam::fv::myNewBuoyancyTurbSource::addSup
(
    const volScalarField& alpha,
    const volScalarField& rho,
    fvMatrix<scalar>& eqn,
    const label fieldi
)
{
    if (fieldi == 1)
    {
        myNewBuoyancyTurbSourceK
        (
            alpha,
            rho,
            eqn,
            fieldi
        );
        return;
    }

    calcB();

    if (isEpsilon_)
    {
        myNewBuoyancyTurbSourceEpsilon
        (
            alpha,
            rho,
            eqn,
            fieldi
        );
    }
}
