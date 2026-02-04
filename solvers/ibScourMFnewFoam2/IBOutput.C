#include "IBOutput.H"
#include "interpolationCellPoint.H"

#include <algorithm>
#include <fstream>
#include <limits>

// ======================================================
// samplePacket + MPI streaming
// ======================================================

struct samplePacket
{
    label proc;
    scalar x, y, z;
    bool valid;

    samplePacket()
    :
        proc(Pstream::myProcNo()),
        x(0), y(0), z(0),
        valid(false)
    {}

    samplePacket(scalar a, scalar b, scalar c, bool v)
    :
        proc(Pstream::myProcNo()),
        x(a), y(b), z(c),
        valid(v)
    {}
};

// Required for reduce(), gather-scatter
Ostream& operator<<(Ostream& os, const samplePacket& p)
{
    os << p.proc << " " << p.x << " " << p.y << " " << p.z << " " << p.valid;
    return os;
}

Istream& operator>>(Istream& is, samplePacket& p)
{
    is >> p.proc >> p.x >> p.y >> p.z >> p.valid;
    return is;
}

// ======================================================
// Correct OpenFOAM-5.x reduce() operator
// Must RETURN samplePacket
// ======================================================

class sampleMinOp
{
public:
    samplePacket operator()(const samplePacket& a, const samplePacket& b) const
    {
        if (!a.valid && b.valid) return b;
        if (!b.valid && a.valid) return a;

        if (a.valid && b.valid)
            return (b.proc < a.proc ? b : a);

        return a; // neither valid
    }
};

// ======================================================
// Constructor
// ======================================================

IBOutput::IBOutput(const fvMesh& mesh)
:
    mesh_(mesh)
{
    readDict_();
}

// ======================================================
// Dictionary loading
// ======================================================

void IBOutput::readDict_()
{
    fileName dictPath(mesh_.time().constant()/"ibOutput");

    if (!isFile(dictPath))
    {
        Warning << "ibOutput not found\n";
        fields_.clear();
        probePoints_.clear();
        lines_.clear();
        surfaces_.clear();
        return;
    }

    dict_ = dictionary(IFstream(dictPath)());

    if (dict_.found("fields"))
        dict_.lookup("fields") >> fields_;

    if (dict_.found("probes"))
        dict_.lookup("probes") >> probePoints_;

    // Lines
    if (dict_.found("lines"))
    {
        const List<dictionary> L(dict_.lookup("lines"));
        lines_.setSize(L.size());

        forAll(L, i)
        {
            L[i].lookup("name") >> lines_[i].name;
            L[i].lookup("start") >> lines_[i].start;
            L[i].lookup("end")   >> lines_[i].end;
            L[i].lookup("nPoints") >> lines_[i].nPoints;

            lines_[i].nPoints = std::max<label>(2, lines_[i].nPoints);
        }
    }

    // Surfaces
    if (dict_.found("surfaces"))
    {
        const List<dictionary> S(dict_.lookup("surfaces"));
        surfaces_.setSize(S.size());

        forAll(S, i)
        {
            S[i].lookup("name") >> surfaces_[i].name;
            S[i].lookup("origin") >> surfaces_[i].origin;
            S[i].lookup("normal") >> surfaces_[i].normal;
            S[i].lookup("nx") >> surfaces_[i].nx;
            S[i].lookup("ny") >> surfaces_[i].ny;
            S[i].lookup("dx") >> surfaces_[i].dx;
            S[i].lookup("dy") >> surfaces_[i].dy;

            surfaces_[i].nx = std::max<label>(1, surfaces_[i].nx);
            surfaces_[i].ny = std::max<label>(1, surfaces_[i].ny);
            surfaces_[i].dx = std::max<scalar>(VSMALL, surfaces_[i].dx);
            surfaces_[i].dy = std::max<scalar>(VSMALL, surfaces_[i].dy);
        }
    }
}

void IBOutput::ensureDir_(const fileName& d) const
{
    if (!isDir(d)) mkDir(d);
}

// ======================================================
// Build surface basis
// ======================================================

void IBOutput::buildPlaneBasis_(const vector& n0, vector& u, vector& v) const
{
    vector n = n0 / (mag(n0) + SMALL);

    vector ref = (mag(n & vector(1,0,0)) < 0.9)
        ? vector(1,0,0)
        : vector(0,1,0);

    u = n ^ ref;

    if (mag(u) < VSMALL)
    {
        ref = vector(0,0,1);
        u = n ^ ref;
        if (mag(u) < VSMALL)
            u = vector(1,0,0);
    }

    u /= (mag(u) + SMALL);
    v = n ^ u;
    v /= (mag(v) + SMALL);
}

// ======================================================
// MPI-safe gather
// ======================================================

scalar IBOutput::gatherScalar_(scalar val, bool ok) const
{
    samplePacket p;
    if (ok)
    {
        p.valid = true;
        p.x = val;
    }

    reduce(p, sampleMinOp()); // value replaced by best packet

    if (!Pstream::master())
        return std::numeric_limits<scalar>::quiet_NaN();

    return p.valid ? p.x : std::numeric_limits<scalar>::quiet_NaN();
}

vector IBOutput::gatherVector_(vector val, bool ok) const
{
    samplePacket p;
    if (ok)
    {
        p.valid = true;
        p.x = val.x();
        p.y = val.y();
        p.z = val.z();
    }

    reduce(p, sampleMinOp());

    scalar nanv = std::numeric_limits<scalar>::quiet_NaN();

    if (!Pstream::master())
        return vector(nanv, nanv, nanv);

    if (!p.valid)
        return vector(nanv, nanv, nanv);

    return vector(p.x, p.y, p.z);
}

// ======================================================
// Interpolation
// ======================================================

scalar IBOutput::interpolateSafe_(const volScalarField& fld, const point& p) const
{
    label cellI = mesh_.findCell(p);
    scalar val = 0;
    bool ok = false;

    if (cellI >= 0)
    {
        interpolationCellPoint<scalar> I(fld);
        val = I.interpolate(p, cellI);
        ok = true;
    }

    return gatherScalar_(val, ok);
}

vector IBOutput::interpolateSafe_(const volVectorField& fld, const point& p) const
{
    label cellI = mesh_.findCell(p);
    vector val(Zero);
    bool ok = false;

    if (cellI >= 0)
    {
        interpolationCellPoint<vector> I(fld);
        val = I.interpolate(p, cellI);
        ok = true;
    }

    return gatherVector_(val, ok);
}

// ======================================================
// File headers
// ======================================================

void IBOutput::writeProbesHeader_
(
    const word& f, bool vec, const fileName& fp
) const
{
    std::ofstream out(fp.c_str(), std::ios::app);

    out << "# Probes for field " << f << "\n# time ";
    forAll(probePoints_, i)
    {
        if (vec)
            out << f << "_" << i << "_x "
                << f << "_" << i << "_y "
                << f << "_" << i << "_z ";
        else
            out << f << "_" << i << " ";
    }
    out << "\n";
}

void IBOutput::writeLineHeader_
(
    const lineSample& L, const word& f, bool vec, const fileName& fp
) const
{
    std::ofstream out(fp.c_str(), std::ios::app);
    out << "# Line " << L.name << " field " << f << "\n";
    out << "# s X Y Z value\n";
}

void IBOutput::writeSurfaceHeader_
(
    const surfaceSample& S, const word& f, bool vec, const fileName& fp
) const
{
    std::ofstream out(fp.c_str(), std::ios::app);
    out << "# Surface " << S.name << " field " << f << "\n";
    out << "# i j X Y Z value\n";
}

// ======================================================
// Probes
// ======================================================

void IBOutput::sampleProbes_
(
    const word& f,
    const volScalarField& s,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/probes");
    ensureDir_(dir);

    fileName fp(dir/(f + ".txt"));
    if (!isFile(fp))
        writeProbesHeader_(f, false, fp);

    std::ofstream out(fp.c_str(), std::ios::app);

    out << t.timeOutputValue();
    forAll(probePoints_, i)
        out << " " << interpolateSafe_(s, probePoints_[i]);
    out << "\n";
}

void IBOutput::sampleProbes_
(
    const word& f,
    const volVectorField& v,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/probes");
    ensureDir_(dir);

    fileName fp(dir/(f + ".txt"));
    if (!isFile(fp))
        writeProbesHeader_(f, true, fp);

    std::ofstream out(fp.c_str(), std::ios::app);

    out << t.timeOutputValue();
    forAll(probePoints_, i)
    {
        vector R = interpolateSafe_(v, probePoints_[i]);
        out << " " << R.x() << " " << R.y() << " " << R.z();
    }
    out << "\n";
}

// ======================================================
// Lines
// ======================================================

void IBOutput::sampleLines_
(
    const word& f,
    const volScalarField& s,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/lines");
    ensureDir_(dir);

    forAll(lines_, k)
    {
        const lineSample& L = lines_[k];
        fileName fp(dir/(L.name + "_" + f + ".txt"));

        if (!isFile(fp))
            writeLineHeader_(L, f, false, fp);

        std::ofstream out(fp.c_str(), std::ios::app);
        out << "time " << t.timeOutputValue() << "\n";

        vector d = L.end - L.start;

        for (label i=0; i<L.nPoints; i++)
        {
            scalar sPar = scalar(i)/scalar(L.nPoints - 1);
            point P = L.start + d*sPar;
            scalar R = interpolateSafe_(s, P);

            out << sPar << " "
                << P.x() << " " << P.y() << " " << P.z() << " "
                << R << "\n";
        }
        out << "\n";
    }
}

void IBOutput::sampleLines_
(
    const word& f,
    const volVectorField& v,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/lines");
    ensureDir_(dir);

    forAll(lines_, k)
    {
        const lineSample& L = lines_[k];
        fileName fp(dir/(L.name + "_" + f + ".txt"));

        if (!isFile(fp))
            writeLineHeader_(L, f, true, fp);

        std::ofstream out(fp.c_str(), std::ios::app);
        out << "time " << t.timeOutputValue() << "\n";

        vector d = L.end - L.start;

        for (label i=0; i<L.nPoints; i++)
        {
            scalar sPar = scalar(i)/scalar(L.nPoints - 1);
            point P = L.start + d*sPar;
            vector R = interpolateSafe_(v, P);

            out << sPar << " "
                << P.x() << " " << P.y() << " " << P.z() << " "
                << R.x() << " " << R.y() << " " << R.z() << "\n";
        }
        out << "\n";
    }
}

// ======================================================
// Surfaces
// ======================================================

void IBOutput::sampleSurfaces_
(
    const word& f,
    const volScalarField& s,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/surfaces");
    ensureDir_(dir);

    forAll(surfaces_, k)
    {
        const surfaceSample& S = surfaces_[k];
        fileName fp(dir/(S.name + "_" + f + ".txt"));

        if (!isFile(fp))
            writeSurfaceHeader_(S, f, false, fp);

        std::ofstream out(fp.c_str(), std::ios::app);
        
        vector u, v; 
        buildPlaneBasis_(S.normal, u, v);

        out << "time " << t.timeOutputValue() << "\n";

        for (label j=0; j<S.ny; j++)
        {
            for (label i=0; i<S.nx; i++)
            {
                point P =
                    S.origin +
                    scalar(i)*S.dx*u +
                    scalar(j)*S.dy*v;

                scalar R = interpolateSafe_(s, P);

                out << i << " " << j << " "
                    << P.x() << " " << P.y() << " " << P.z() << " "
                    << R << "\n";
            }
        }
        out << "\n";
    }
}
        
void IBOutput::sampleSurfaces_
(
    const word& f,
    const volVectorField& vFld,
    const Time& t
) const
{
    if (!Pstream::master()) return;

    fileName dir("postProcessing/ibOutput/surfaces");
    ensureDir_(dir);

    forAll(surfaces_, k)
    {
        const surfaceSample& S = surfaces_[k];
        fileName fp(dir/(S.name + "_" + f + ".txt"));

        if (!isFile(fp))
            writeSurfaceHeader_(S, f, true, fp);

        std::ofstream out(fp.c_str(), std::ios::app);

        vector u, v;
        buildPlaneBasis_(S.normal, u, v);

        out << "time " << t.timeOutputValue() << "\n";

        for (label j=0; j<S.ny; j++)
        {
            for (label i=0; i<S.nx; i++)
            {
                point P =
                    S.origin +
                    scalar(i)*S.dx*u +
                    scalar(j)*S.dy*v;

                vector R = interpolateSafe_(vFld, P);

                out << i << " " << j << " "
                    << P.x() << " " << P.y() << " " << P.z() << " "
                    << R.x() << " " << R.y() << " " << R.z() << "\n";
            }
        }
        out << "\n";
    }
}

// ======================================================
// Write-all wrapper
// ======================================================

void IBOutput::writeAll(const Time& t)
{
    readDict_();

    forAll(fields_, i)
    {
        const word& f = fields_[i];

        if (mesh_.foundObject<volScalarField>(f))
        {
            const volScalarField& s = mesh_.lookupObject<volScalarField>(f);

            sampleProbes_(f, s, t);
            sampleLines_(f, s, t);
            sampleSurfaces_(f, s, t);
        }
        else if (mesh_.foundObject<volVectorField>(f))
        {
            const volVectorField& v = mesh_.lookupObject<volVectorField>(f);

            sampleProbes_(f, v, t);
            sampleLines_(f, v, t);
            sampleSurfaces_(f, v, t);
        }
        else if (Pstream::master())
        {
            Warning << "Field " << f << " not found\n";
        }
    }
}
