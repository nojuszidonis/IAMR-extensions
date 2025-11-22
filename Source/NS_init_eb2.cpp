#include <NavierStokesBase.H>
using namespace amrex;

#ifdef AMREX_USE_EB
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_EB2.H>
#include <AMReX_EB2_IF.H>
#include <AMReX_Geometry.H>
#include <AMReX_ParmParse.H>
#include <EBUserDefined.H>
#include <NSB_K.H>

#include "AMReX_PlotFileUtil.H"
#include "AMReX_VisMF.H"



inline bool NavierStokesBase::ebInitialized() {
    return eb_initialized;
}

#if (AMREX_SPACEDIM == 3)
static void reentrant_profile(std::vector<amrex::RealVect>& points) {
    amrex::RealVect p;

    p = amrex::RealVect(AMREX_D_DECL(36.193 * 0.1, 7.8583 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(35.924 * 0.1, 7.7881 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(35.713 * 0.1, 7.5773 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(35.643 * 0.1, 7.3083 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(35.3 * 0.1, 7.0281 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(35.421 * 0.1, 6.241 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(34.82 * 0.1, 5.686 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(30.539 * 0.1, 3.5043 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(29.677 * 0.1, 2.6577 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(29.457 * 0.1, 1.47 * 0.1, 0.0));
    points.push_back(p);
    // p = amrex::RealVect(AMREX_D_DECL(29.38*0.1, -1.1038*0.1, 0.0));
    // points.push_back(p);
    // p = amrex::RealVect(AMREX_D_DECL(29.3*0.1, -2.7262*0.1, 0.0));
    // points.push_back(p);
    // p = amrex::RealVect(AMREX_D_DECL(29.273*0.1, -4.3428*0.1, 0.0));
    // points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(28.364 * 0.1, -5.7632 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(27.151 * 0.1, -6.8407 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(25.694 * 0.1, -7.5555 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(24.035 * 0.1, -7.8586 * 0.1, 0.0));
    points.push_back(p);
    p = amrex::RealVect(AMREX_D_DECL(22.358 * 0.1, -7.6902 * 0.1, 0.0));
    points.push_back(p);
}
#endif

// called in main before Amr->init(start,stop)
void initialize_EB2(const Geometry& geom, int required_coarsening_level,
                    int max_coarsening_level) {

    // read in EB parameters
    ParmParse ppeb2("eb2");
    std::string geom_type;
    ppeb2.get("geom_type", geom_type);

    if (geom_type == "combustor") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'combustor' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        ParmParse pp("combustor");

        Real fwl;
        pp.get("far_wall_loc", fwl);

        EB2::PlaneIF farwall({AMREX_D_DECL(fwl, 0., 0.)},
                             {AMREX_D_DECL(1., 0., 0.)});

        Vector<Real> pl1pt, pl2pt, pl2nm, pl3pt;
        pp.getarr("ramp_plane1_point", pl1pt);
        pp.getarr("ramp_plane2_point", pl2pt);
        pp.getarr("ramp_plane2_normal", pl2nm);
        pp.getarr("ramp_plane3_point", pl3pt);

        auto ramp = EB2::makeIntersection(EB2::PlaneIF({pl1pt[0], pl1pt[1], 0.},
                                                       {0., -1., 0.}),
                                          EB2::PlaneIF({pl2pt[0], pl2pt[1], 0.},
                                                       {pl2nm[0], pl2nm[1], 0.}),
                                          EB2::PlaneIF({pl3pt[0], pl3pt[1], 0.},
                                                       {1., 0., 0.}));

        Vector<Real> pipelo, pipehi;
        pp.getarr("pipe_lo", pipelo);
        pp.getarr("pipe_hi", pipehi);

        EB2::BoxIF pipe({pipelo[0], pipelo[1], -1.}, {pipehi[0], pipehi[1], 1.}, false);

        // where does plane 1 and plane 2 intersect?
        Real k2 = std::abs(pl2nm[0] / pl2nm[1]);
        Real secty = pl2pt[1] + k2 * (pl3pt[0] - pl2pt[0]);
        // How much do we cut?
        Real dx = geom.CellSize(0);
        Real dycut = 4. * (1. + max_coarsening_level) * std::min(dx, k2 * dx);
        EB2::BoxIF flat_corner({pl3pt[0], 0., -1.}, {1.e10, secty + dycut, 1.}, false);

        auto polys = EB2::makeUnion(farwall, ramp, pipe, flat_corner);

        // Real lenx = Geometry::ProbLength(0);
        // Real leny = Geometry::ProbLength(1);
        Real lenx = DefaultGeometry().ProbLength(0);
        Real leny = DefaultGeometry().ProbLength(1);
        auto pr = EB2::translate(EB2::lathe(polys), {lenx * 0.5, leny * 0.5, 0.});

        auto gshop = EB2::makeShop(pr);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "Piston-Cylinder") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'Piston-Cylinder' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        EB2::SplineIF Piston;

        std::vector<amrex::RealVect> splpts;
        reentrant_profile(splpts);
        Piston.addSplineElement(splpts);

        amrex::RealVect p;
        std::vector<amrex::RealVect> lnpts;

        p = amrex::RealVect(AMREX_D_DECL(22.358 * 0.1, -7.6902 * 0.1, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(1.9934 * 0.1, 3.464 * 0.1, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(0.0 * 0.1, 3.464 * 0.1, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        p = amrex::RealVect(AMREX_D_DECL(49.0 * 0.1, 7.8583 * 0.1, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(36.193 * 0.1, 7.8583 * 0.1, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        EB2::CylinderIF cylinder(48.0 * 0.1, 70.0 * 0.1, 2, {0.0, 0.0, -10.0 * 0.1}, true);

        auto revolvePiston = EB2::lathe(Piston);
        // auto PistonComplement = EB2::makeComplement(revolvePiston);
        // auto PistonCylinder = EB2::makeIntersection(revolvePiston, cylinder);
        auto PistonCylinder = EB2::makeUnion(revolvePiston, cylinder);
        auto gshop = EB2::makeShop(PistonCylinder);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "Line-Piston-Cylinder") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'Line-Piston-Cylinder' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        EB2::SplineIF Piston;
        std::vector<amrex::RealVect> lnpts;
        amrex::RealVect p;

        Real scaleFact;
        scaleFact = 0.0025;  // MKS

        p = amrex::RealVect(AMREX_D_DECL(49.0 * 0.1 * scaleFact, 7.8583 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(36.193 * 0.1 * scaleFact, 7.8583 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        p = amrex::RealVect(AMREX_D_DECL(36.193 * 0.1 * scaleFact, 7.8583 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(24.035 * 0.1 * scaleFact, -7.8586 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        p = amrex::RealVect(AMREX_D_DECL(24.035 * 0.1 * scaleFact, -7.8586 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(20.0 * 0.1 * scaleFact, -7.8586 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        p = amrex::RealVect(AMREX_D_DECL(20.0 * 0.1 * scaleFact, -7.8586 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(1.9934 * 0.1 * scaleFact, 3.464 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);
        lnpts.clear();

        p = amrex::RealVect(AMREX_D_DECL(1.9934 * 0.1 * scaleFact, 3.464 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        p = amrex::RealVect(AMREX_D_DECL(0.09061 * 0.1 * scaleFact, 3.464 * 0.1 * scaleFact, 0.0));
        lnpts.push_back(p);
        Piston.addLineElement(lnpts);

        EB2::CylinderIF cylinder(48.0 * 0.1 * scaleFact, 70.0 * 0.1 * scaleFact, 2, {0.0, 0.0, -10.0 * 0.1 * scaleFact}, true);

        auto revolvePiston = EB2::lathe(Piston);
        auto PistonCylinder = EB2::makeUnion(revolvePiston, cylinder);
        auto gshop = EB2::makeShop(PistonCylinder);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "double_sphere") {
#if (AMREX_SPACEDIM == 2)
        using namespace amrex;

        ParmParse pp("double_sphere");
        Real radius;
        Vector<Real> center1, center2;

        // Read radius and both centers from inputs file
        pp.get("radius", radius);
        pp.getarr("center1", center1, 0, 2);  // e.g. 0.5 1.0
        pp.getarr("center2", center2, 0, 2);  // e.g. 1.5 1.0

        EB2::SphereIF sphere1(radius, {center1[0], center1[1]}, false);
        EB2::SphereIF sphere2(radius, {center2[0], center2[1]}, false);

        // Union the two shapes
        auto both_spheres = EB2::makeUnion(sphere1, sphere2);

        // Make GeometryShop and build EB2
        auto gshop = EB2::makeShop(both_spheres);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#else
        Abort("geom_type 'double_sphere' only supported in 2D");
#endif
    }

    else if (geom_type == "triple_sphere") {
#if (AMREX_SPACEDIM == 2)
        using namespace amrex;

        ParmParse pp("triple_sphere");
        Real radius;
        Vector<Real> center1, center2, center3;

        // Read radius and three centers from inputs file
        pp.get("radius", radius);
        pp.getarr("center1", center1, 0, 2);  // e.g. 0.5 0.5
        pp.getarr("center2", center2, 0, 2);  // e.g. 1.0 0.5
        pp.getarr("center3", center3, 0, 2);  // e.g. 1.5 0.5

        EB2::SphereIF sphere1(radius, {center1[0], center1[1]}, false);
        EB2::SphereIF sphere2(radius, {center2[0], center2[1]}, false);
        EB2::SphereIF sphere3(radius, {center3[0], center3[1]}, false);

        // Union all three shapes
        auto all_spheres = EB2::makeUnion(sphere1, sphere2, sphere3);

        // Make GeometryShop and build EB2
        auto gshop = EB2::makeShop(all_spheres);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#else
        Abort("geom_type 'triple_sphere' only supported in 2D");
#endif
    }


    else if (geom_type == "Inflow-Pipe") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'Inflow-Pipe' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        // Initialise parameters
        int direction1 = 2;
        int direction2 = 2;
        Real radius1 = 0.018;
        Real radius2 = 0.007;
        Real height1 = 0.01;
        Real height2 = 0.01;
        Vector<Real> centervec1(3);
        Vector<Real> centervec2(3);

        // Get information from inputs file.
        ParmParse pp("pipe");

        pp.query("direction1", direction1);
        pp.query("direction2", direction2);
        pp.query("radius1", radius1);
        pp.query("radius2", radius2);
        pp.query("height1", height1);
        pp.query("height2", height2);
        pp.getarr("center1", centervec1, 0, 3);
        pp.getarr("center2", centervec2, 0, 3);
        Array<Real, 3> center1 = {centervec1[0], centervec1[1], centervec1[2]};
        Array<Real, 3> center2 = {centervec2[0], centervec2[1], centervec2[2]};

        // Compute distance between cylinder centres
        Real offset = 0.0;
        for (int i = 0; i < 3; i++)
            offset += pow(center1[i] - center2[i], 2);
        offset = sqrt(offset);

        // Print info about cylinders
        amrex::Print() << " CYLINDER 1" << std::endl;
        amrex::Print() << " Direction:       " << direction1 << std::endl;
        amrex::Print() << " Radius:    " << radius1 << std::endl;
        amrex::Print() << " Center:    "
                       << center1[0] << ", " << center1[1] << ", " << center1[2] << std::endl;

        amrex::Print() << " CYLINDER 2" << std::endl;
        amrex::Print() << " Direction:       " << direction2 << std::endl;
        amrex::Print() << " Radius:    " << radius2 << std::endl;
        amrex::Print() << " Center:    "
                       << center2[0] << ", " << center2[1] << ", " << center2[2] << std::endl;

        amrex::Print() << "\n Offset:          " << offset << std::endl;

        // Build the implicit function as a union of two cylinders
        EB2::CylinderIF cyl1(radius1, height1, direction1, center1, false);
        EB2::CylinderIF cyl2(radius2, height2, direction2, center2, false);

        auto twocylinders = EB2::makeDifference(cyl1, cyl2);

        // Generate GeometryShop
        auto gshop = EB2::makeShop(twocylinders);

        // Build index space
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "Mixing-Pipe") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'Mixing-Pipe' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        // Initialise parameters
        int direction = 1;
        Real radius = 0.018;
        Real height = 0.01;
        bool internal_flow = true;
        Vector<Real> centervec(3);

        // Get information from inputs file.
        ParmParse pp("pipe");

        pp.query("direction", direction);
        pp.query("radius", radius);
        pp.query("height", height);
        pp.getarr("center", centervec, 0, 3);
        pp.query("internal_flow", internal_flow);
        Array<Real, 3> center = {centervec[0], centervec[1], centervec[2]};

        // Print info about cylinders
        amrex::Print() << " CYLINDER " << std::endl;
        amrex::Print() << " Direction:       " << direction << std::endl;
        amrex::Print() << " Radius:    " << radius << std::endl;
        amrex::Print() << " Center:    "
                       << center[0] << ", " << center[1] << ", " << center[2] << std::endl;



        // Build the implicit function as a union of two cylinders
        EB2::CylinderIF cyl(radius, height, direction, center, internal_flow);

        // Generate GeometryShop
        auto gshop = EB2::makeShop(cyl);
        // Build index space
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "Square-Grid") {
#if (AMREX_SPACEDIM == 2)
        Abort("geom_type 'Square-Grid' only available in 3D");
#elif (AMREX_SPACEDIM == 3)
        // Initialise parameters
        Real dim_L0 = 0.08;
        Real ratio_t0_L0_cross = 0.11;
        Real ratio_t0_stream_thickness = 1.0;

        // Get information from inputs file.
        ParmParse pp("square_grid");

        pp.query("dim_L0", dim_L0);
        pp.query("ratio_t0_L0_cross", ratio_t0_L0_cross);
        pp.query("ratio_t0_stream_thickness", ratio_t0_stream_thickness);


        Real cross_dim_t0 = ratio_t0_L0_cross * dim_L0;
        Real pos_big_square = 0.5 * (dim_L0 + cross_dim_t0);
        Real pos_small_square = 0.5 * (dim_L0 - cross_dim_t0);
        Real stream_length = cross_dim_t0 * ratio_t0_stream_thickness;

        Array<Real, 3> big_square_lo = {0.0, -pos_big_square, -pos_big_square};
        Array<Real, 3> big_square_hi = {stream_length, pos_big_square, pos_big_square};

        Array<Real, 3> small_square_lo = {0.0, -pos_small_square, -pos_small_square};
        Array<Real, 3> small_square_hi = {stream_length, pos_small_square, pos_small_square};


        // Print info about the square grid parameters
        amrex::Print() << " SQUARE GRID PARAMETERS " << std::endl;
        amrex::Print() << " dim_L0:       " << dim_L0 << std::endl;
        amrex::Print() << " computed cross section dim_t0:       " << cross_dim_t0 << std::endl;
        amrex::Print() << " computed streamwise section length:       " << stream_length << std::endl;
        amrex::Print() << " ratio_t0_L0_cross:    " << ratio_t0_L0_cross << std::endl;
        amrex::Print() << " ratio_t0_stream_thickness:    " << ratio_t0_stream_thickness << std::endl;
        amrex::Print() << " pos_big_square:    " << pos_big_square << std::endl;
        amrex::Print() << " pos_small_square:    " << pos_small_square << std::endl;


        // Build the implicit function as a union of two cylinders
        EB2::BoxIF big_square(big_square_lo, big_square_hi, false);
        EB2::BoxIF small_square(small_square_lo, small_square_hi, false);
        auto square_grid = EB2::makeDifference(big_square, small_square);


        // Generate GeometryShop
        auto gshop = EB2::makeShop(square_grid);
        // Build index space
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#endif
    } else if (geom_type == "Triangle") {
#if (AMREX_SPACEDIM == 2)

        using amrex::Real;
        using amrex::Vector;

        ParmParse pp("triangle");

        Vector<Real> p1, p2, p3;
        pp.getarr("point_one", p1, 0, 2);
        pp.getarr("point_two", p2, 0, 2);
        pp.getarr("point_three", p3, 0, 2);

        auto outward_normal = [](const Vector<Real>& a, const Vector<Real>& b) {
            Real dx = b[0] - a[0];
            Real dy = b[1] - a[1];
            return std::array<Real, 2>{-dy, dx};
        };

        EB2::PlaneIF plane1({p1[0], p1[1]}, outward_normal(p1, p2));
        EB2::PlaneIF plane2({p2[0], p2[1]}, outward_normal(p2, p3));
        EB2::PlaneIF plane3({p3[0], p3[1]}, outward_normal(p3, p1));

        auto triangle = EB2::makeIntersection(plane1, plane2, plane3);

        auto gshop = EB2::makeShop(triangle);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);

#else
        Abort("geom_type 'Triangle' only supported in 2D");
#endif
    } else if (geom_type == "Circle") {
#if (AMREX_SPACEDIM == 2)

        using amrex::Real;
        using amrex::Vector;
        using amrex::EB2::makeIntersection;
        using amrex::EB2::PlaneIF;

        ParmParse pp("circle");

        Real radius;
        Vector<Real> center;
        int num_sides = 32;  // More sides = better approximation

        pp.get("radius", radius);
        pp.getarr("center", center, 0, 2);
        pp.query("num_sides", num_sides);  // Optional

        std::vector<PlaneIF> planes;

        for (int i = 0; i < num_sides; ++i) {
            Real theta = 4.0 * M_PI * i / num_sides;
            Real nx = -std::cos(theta);
            Real ny = -std::sin(theta);
            Real px = center[0] + radius * nx;
            Real py = center[1] + radius * ny;

            amrex::RealArray normal = {nx, ny};
            amrex::RealArray point = {px, py};

            planes.emplace_back(point, normal);
        }

        // Intersect all planes to get a polygon that approximates a circle
        auto circle_poly = EB2::makeIntersection(
            planes[0], planes[1], planes[2], planes[3], planes[4], planes[5],
            planes[6], planes[7], planes[8], planes[9], planes[10], planes[11],
            planes[12], planes[13], planes[14], planes[15], planes[16], planes[17],
            planes[18], planes[19], planes[20], planes[21], planes[22], planes[23],
            planes[24], planes[25], planes[26], planes[27], planes[28], planes[29],
            planes[30], planes[31]);



        auto gshop = EB2::makeShop(circle_poly);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);

#else
        Abort("geom_type 'Circle' only supported in 2D");
#endif
    }



    else if (geom_type == "Rectangle") {
#if (AMREX_SPACEDIM == 2)

        Print() << "RECTANGLE BEGINNING" << std::endl;
        using amrex::Real;
        using amrex::Vector;

        ParmParse pp("rectangle");

        Vector<Real> p1, p2, p3, p4;
        pp.getarr("point_one", p1, 0, 2);
        pp.getarr("point_two", p2, 0, 2);
        pp.getarr("point_three", p3, 0, 2);
        pp.getarr("point_four", p4, 0, 2);

        auto outward_normal = [](const Vector<Real>& a, const Vector<Real>& b) {
            Real dx = b[0] - a[0];
            Real dy = b[1] - a[1];
            return std::array<Real, 2>{-dy, dx};
        };

        EB2::PlaneIF plane1({p1[0], p1[1]}, outward_normal(p1, p2));
        EB2::PlaneIF plane2({p2[0], p2[1]}, outward_normal(p2, p3));
        EB2::PlaneIF plane3({p3[0], p3[1]}, outward_normal(p3, p4));
        EB2::PlaneIF plane4({p4[0], p4[1]}, outward_normal(p4, p1));

        auto rectangle = EB2::makeIntersection(plane1, plane2, plane3, plane4);

        auto gshop = EB2::makeShop(rectangle);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
        Print() << "RECTANGLE HAS BEEN BUILT" << std::endl;

#else
        Abort("geom_type 'Rectangle' only supported in 2D");
#endif
    } else if (geom_type == "TrianglePair") {
#if (AMREX_SPACEDIM == 2)

        using amrex::Real;
        using amrex::Vector;

        auto outward_normal = [](const Vector<Real>& a, const Vector<Real>& b) {
            Real dx = b[0] - a[0];
            Real dy = b[1] - a[1];
            return std::array<Real, 2>{-dy, dx};
        };

        auto make_triangle = [&](const std::string& prefix) {
            ParmParse pp(prefix);
            Vector<Real> p1, p2, p3;
            if (!pp.queryarr("point_one", p1, 0, 2)) {
                Abort("Missing required input: " + prefix + ".point_one");
            }
            if (!pp.queryarr("point_two", p2, 0, 2)) {
                Abort("Missing required input: " + prefix + ".point_two");
            }
            if (!pp.queryarr("point_three", p3, 0, 2)) {
                Abort("Missing required input: " + prefix + ".point_three");
            }

            EB2::PlaneIF plane1({p1[0], p1[1]}, outward_normal(p1, p2));
            EB2::PlaneIF plane2({p2[0], p2[1]}, outward_normal(p2, p3));
            EB2::PlaneIF plane3({p3[0], p3[1]}, outward_normal(p3, p1));
            return EB2::makeIntersection(plane1, plane2, plane3);
        };

        auto triangle1 = make_triangle("triangle1");
        auto triangle2 = make_triangle("triangle2");

        auto both = EB2::makeUnion(triangle1, triangle2);

        auto gshop = EB2::makeShop(both);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);

#else
        Abort("geom_type 'TrianglePair' only supported in 2D");
#endif
    } else if (geom_type == "RotatedSquare") {
#if (AMREX_SPACEDIM == 2)
        using amrex::Real;
        using amrex::Vector;
        using EB2::PlaneIF;

        const auto& plo = geom.ProbLoArray();
        const auto& phi = geom.ProbHiArray();

        Real xmid = 0.5 * (plo[0] + phi[0]);
        Real ymid = 0.5 * (plo[1] + phi[1]);

        Real L = 0.4;  // Side length
        Real half_diag = 0.5 * L * std::sqrt(2.0);

        Vector<PlaneIF> planes;

        for (int i = 0; i < 4; ++i) {
            Real theta = M_PI / 4.0 + i * M_PI / 2.0;
            std::array<Real, 2> normal = {std::cos(theta), std::sin(theta)};
            std::array<Real, 2> base = {
                xmid + (half_diag + 1e-6) * normal[0],
                ymid + (half_diag + 1e-6) * normal[1]};
            planes.emplace_back(PlaneIF(base, normal));
        }

        auto square = EB2::makeUnion(planes[0], planes[1], planes[2], planes[3]);
        auto gshop = EB2::makeShop(square);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#else
        Abort("geom_type 'RotatedSquare' only supported in 2D");
#endif
    } else if (geom_type == "TriangularCavity") {
#if (AMREX_SPACEDIM == 2)
        using amrex::Real;
        using amrex::Vector;
        using EB2::PlaneIF;

        const auto& plo = geom.ProbLoArray();
        const auto& phi = geom.ProbHiArray();

        std::array<Real, 2> base = {1.0, 0.1};

        std::array<Real, 2> n1 = {0.5, 1.0};
        // std::array<Real, 2> n1 = {-4.0, 1.0};
        std::array<Real, 2> n2 = {-0.5, 1.0};


        PlaneIF plane1(base, n1);
        PlaneIF plane2(base, n2);

        auto triangle = EB2::makeIntersection(plane1, plane2);
        auto gshop = EB2::makeShop(triangle);
        EB2::Build(gshop, geom, required_coarsening_level, max_coarsening_level);
#else
        Abort("geom_type 'TriangularCavity' only supported in 2D");
#endif
    }



    else if (geom_type == "UserDefined") {
        EBUserDefined(geom, required_coarsening_level, max_coarsening_level);
    } else {
        EB2::Build(geom, required_coarsening_level, max_coarsening_level);
    }
}

void NavierStokesBase::init_eb(const Geometry& /*level_geom*/, const BoxArray& /*ba*/, const DistributionMapping& /*dm*/) {
    // Build the geometry information; this is done for each new set of grids
    initialize_eb2_structs();
}

void NavierStokesBase::initialize_eb2_structs() {

    amrex::Print() << "Initializing EB2 structs" << std::endl;

    // NOTE: THIS NEEDS TO BE REPLACED WITH A FLAGFAB

    // n.b., could set this to 1 if geometry is all_regular as an optimization
    no_eb_in_domain = false;

    //  1->regular, 0->irregular, -1->covered, 2->outside
    ebmask.define(grids, dmap, 1, 0);

    const auto& ebfactory = dynamic_cast<EBFArrayBoxFactory const&>(Factory());

    // These are the data sources
    volfrac = &(ebfactory.getVolFrac());
    areafrac = ebfactory.getAreaFrac();
    facecent = ebfactory.getFaceCent();

    auto const& flags = ebfactory.getMultiEBCellFlagFab();

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(*volfrac, false); mfi.isValid(); ++mfi) {
        BaseFab<int>& mfab = ebmask[mfi];
        const Box tbox = mfi.growntilebox();
        const Box bx = mfi.tilebox();
        const EBCellFlagFab& flagfab = flags[mfi];

        FabType typ = flagfab.getType(tbox);

        if (typ == FabType::regular) {
            const auto& mask = ebmask.array(mfi);
            amrex::ParallelFor(bx, [mask] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                mask(i, j, k) = 1;
            });
        } else if (typ == FabType::covered) {
            const auto& mask = ebmask.array(mfi);
            amrex::ParallelFor(bx, [mask] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                mask(i, j, k) = -1;
            });
        } else if (typ == FabType::singlevalued) {
            for (BoxIterator bit(tbox); bit.ok(); ++bit) {
                const EBCellFlag& flag = flagfab(bit(), 0);

                if (!(flag.isRegular() || flag.isCovered())) {
                    if (mfab.box().contains(bit())) mfab(bit()) = 0;
                } else {
                    if (flag.isRegular()) {
                        if (mfab.box().contains(bit())) mfab(bit()) = 1;
                    } else if (flag.isCovered()) {
                        if (mfab.box().contains(bit())) mfab(bit()) = -1;
                    } else {
                        if (mfab.box().contains(bit())) mfab(bit()) = 2;
                    }
                }
            }
        } else {
            amrex::Print() << "unknown (or multivalued) fab type" << std::endl;
            amrex::Abort();
        }
    }
}

void NavierStokesBase::define_body_state() {
    if (no_eb_in_domain) return;

    // Scan over data and find a point in the fluid to use to
    // set computable values in cells outside the domain
    if (!body_state_set) {
        bool foundPt = false;
        const MultiFab& S = get_new_data(State_Type);
        AMREX_ASSERT(S.boxArray() == ebmask.boxArray());
        AMREX_ASSERT(S.DistributionMap() == ebmask.DistributionMap());

        body_state.resize(S.nComp(), 0);
        for (MFIter mfi(S, false); mfi.isValid() && !foundPt; ++mfi) {
            const Box vbox = mfi.validbox();
            const BaseFab<int>& m = ebmask[mfi];
            const FArrayBox& fab = S[mfi];
            AMREX_ASSERT(m.box().contains(vbox));

            // TODO: Remove this dog and do this work in fortran
            for (BoxIterator bit(vbox); bit.ok() && !foundPt; ++bit) {
                const IntVect& iv = bit();
                if (m(iv, 0) == 1) {
                    foundPt = true;
                    for (int n = 0; n < S.nComp(); ++n) {
                        body_state[n] = fab(iv, n);
                    }
                }
            }
        }



        // Find proc with lowest rank to find valid point, use that for all
        std::vector<int> found(ParallelDescriptor::NProcs(), 0);
        found[ParallelDescriptor::MyProc()] = (int)foundPt;
        ParallelDescriptor::ReduceIntSum(&(found[0]), int(found.size()));
        int body_rank = -1;
        int found_size = static_cast<int>(found.size());
        for (int i = 0; i < found_size; ++i) {
            if (found[i] == 1) {
                body_rank = i;
            }
        }
        AMREX_ASSERT(body_rank >= 0);
        ParallelDescriptor::Bcast(&(body_state[0]), body_state.size(), body_rank);
        body_state_set = true;
    }
}

void NavierStokesBase::set_body_state(MultiFab& S) {
    if (no_eb_in_domain) {
        return;
    }



    if (!body_state_set) {
        define_body_state();
    }

    AMREX_ASSERT(S.nComp() == static_cast<int>(body_state.size()));
    int nc = S.nComp();
    int l_covered_val = -1;

    // Need a GPU copy of body_state that's not a static attribute of the NSB class
    AsyncArray<amrex::Real> body_state_lcl(body_state.data(), nc);

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(S, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& state_arr = S.array(mfi);
        auto const& mask = ebmask.array(mfi);
        Real* state_lcl = body_state_lcl.data();
        amrex::ParallelFor(bx, [state_arr, mask, nc, l_covered_val, state_lcl] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            set_body_state_k(i, j, k, nc, state_lcl, l_covered_val, mask, state_arr);
        });
    }
}
#endif
