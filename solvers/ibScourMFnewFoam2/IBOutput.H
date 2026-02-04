#ifndef IBOUTPUT_H
#define IBOUTPUT_H

#include "fvCFD.H"
#include "volFields.H"
#include "dictionary.H"
#include "OSspecific.H"

class IBOutput
{
private:
    const fvMesh& mesh_;
    dictionary dict_;

    List<word> fields_;
    List<point> probePoints_;

    struct lineSample
    {
        word name;
        point start;
        point end;
        label nPoints;
    };
    List<lineSample> lines_;

    struct surfaceSample
    {
        word name;
        point origin;
        vector normal;
        label nx, ny;
        scalar dx, dy;
    };
    List<surfaceSample> surfaces_;

    void readDict_();
    void ensureDir_(const fileName&) const;
    void buildPlaneBasis_(const vector&, vector&, vector&) const;

    void writeProbesHeader_(const word&, bool, const fileName&) const;
    void writeLineHeader_(const lineSample&, const word&, bool, const fileName&) const;
    void writeSurfaceHeader_(const surfaceSample&, const word&, bool, const fileName&) const;

    scalar interpolateSafe_(const volScalarField&, const point&) const;
    vector interpolateSafe_(const volVectorField&, const point&) const;

    scalar gatherScalar_(scalar, bool) const;
    vector gatherVector_(vector, bool) const;

    void sampleProbes_(const word&, const volScalarField&, const Time&) const;
    void sampleProbes_(const word&, const volVectorField&, const Time&) const;

    void sampleLines_(const word&, const volScalarField&, const Time&) const;
    void sampleLines_(const word&, const volVectorField&, const Time&) const;

    void sampleSurfaces_(const word&, const volScalarField&, const Time&) const;
    void sampleSurfaces_(const word&, const volVectorField&, const Time&) const;

public:
    explicit IBOutput(const fvMesh&);
    void writeAll(const Time&);
};

#endif
