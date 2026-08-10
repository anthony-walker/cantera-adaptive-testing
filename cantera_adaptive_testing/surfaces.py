class Surface(object):
    def __init__(self):
        self.surface = None
        self.sphase = None
        self.bphase = None
        self.fuel = ""


class PlatinumSmall(Surface):
    def __init__(self, *args, **kwargs):
        super(PlatinumSmall, self).__init__(*args, **kwargs)
        self.surface = 'PT(S):1.0'
        self.fuel = "CH4:1.0"
        self.sphase = 'surface-small'


class PlatinumMedium(Surface):
    def __init__(self, *args, **kwargs):
        super(PlatinumMedium, self).__init__(*args, **kwargs)
        self.surface = 'Pt(9):1.0'
        self.fuel = "CH4:1.0"
        self.sphase = 'surface-medium'


class PlatinumLarge(Surface):
    def __init__(self, *args, **kwargs):
        super(PlatinumLarge, self).__init__(*args, **kwargs)
        self.surface = 'Pt(9):0.1'
        self.fuel = "CH4:1.0"
        self.sphase = 'surface-large'


class PlatinumSmallLC(Surface):
    """Case-corrected copy of pt-small.yaml (classic Deutschmann Pt/CH4
    mechanism, 26th Symp. Combustion 1996): 11 species / 24 reactions,
    15 touching gas species, 2 coverage dependencies. Reactions
    lowercased to match TwoMethylnonadecanePt's gas species naming
    convention (h2/o2/... vs pt-small.yaml's own H2/O2/...) -- see
    pt-small-lc.yaml for the root-cause note. Pair with
    TwoMethylnonadecanePt.
    """
    def __init__(self, *args, **kwargs):
        super(PlatinumSmallLC, self).__init__(*args, **kwargs)
        self.surface = 'PT(S):1.0'
        self.fuel = "ch4:1.0"
        self.sphase = 'surface-small-lc'


class PlatinumEdge(Surface):
    """RMG pre-reduction 'edge' Pt(111) exhaust-oxidation surface
    (pt-exhaust-edge-29-849.yaml): 849 surface species / 3736 reactions,
    no coverage dependencies, same paper/job as PlatinumLarge's
    flux-reduced core. Framing: RMG's full unreduced candidate network,
    a solver/Jacobian scale stress test (14.4x PlatinumLarge) rather
    than validated combustion chemistry -- edge species carry rougher
    estimated thermo/kinetics than the flux-converged core. Pair with
    PtExhaustEdge. Numerically: single-stage evaluation costs ~30-100x
    a small Pt mechanism even with the preconditioner mandatory;
    per-stage wall heat loss was found to fully quench a chain at any
    tested loading (thermal time constant << reaction induction delay)
    -- use egr_catalytic_chain with wall_u=0 (adiabatic) if chaining.
    """
    def __init__(self, *args, **kwargs):
        super(PlatinumEdge, self).__init__(*args, **kwargs)
        self.surface = 'Pt(9):1.0'
        self.fuel = "CH4(1):1.0"
        self.sphase = 'surface1'


class NickelCracker(Surface):
    """NH3-decomposition Ni surface (ni-surf.yaml via c3-nh3-*.yaml):
    Appari et al., Chem. Eng. Sci. 66 (2011) 5184-5191. 8 adsorbates +
    NI(S), 22 irreversible reactions, no coverage dependencies. Pair
    with AmmoniaC3 / AmmoniaC3Full and the cracker_combustor problem.
    """
    def __init__(self, *args, **kwargs):
        super(NickelCracker, self).__init__(*args, **kwargs)
        self.surface = 'NI(S):1.0'
        self.fuel = "NH3:1.0"
        self.sphase = 'surface-nickel'


class CarbonDeposition(Surface):
    """Pyrolytic-carbon deposition surface (carbon-dep.yaml via
    norinaga-245-827.yaml): 2 site species + bulk C(B) growth.
    Requires a model whose mechanism file embeds the
    'surface-deposition' and 'carbon-bulk' phases (EthylenePyrolysis).
    """
    def __init__(self, *args, **kwargs):
        super(CarbonDeposition, self).__init__(*args, **kwargs)
        self.surface = 'CSH(S):0.8, CS(S):0.2'
        self.fuel = "C2H4:1.0"
        self.sphase = 'surface-deposition'
        self.bphase = 'carbon-bulk'
