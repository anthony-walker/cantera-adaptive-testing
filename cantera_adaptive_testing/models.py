from .model_base import ModelBase
import cantera as ct


class GAS_DEF(ModelBase):
    def __init__(self, *args, **kwargs):
        super(GAS_DEF, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('gas-def.yaml')
        self.fuel = 'CH4:1.0'


class Hydrogen(ModelBase):
    def __init__(self, *args, **kwargs):
        super(Hydrogen, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('hydrogen-10-28.yaml')
        self.fuel = 'H2:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 990)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class GRI(ModelBase):
    def __init__(self, *args, **kwargs):
        super(GRI, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('gri-mech-55-325.yaml')
        self.fuel = 'CH4:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1625)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class A1(ModelBase):
    def __init__(self, *args, **kwargs):
        super(A1, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('a1-119-841.yaml')
        self.fuel = 'POSF10264:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class A2(ModelBase):
    def __init__(self, *args, **kwargs):
        super(A2, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('a2-119-841.yaml')
        self.fuel = 'POSF10325:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class A3(ModelBase):
    def __init__(self, *args, **kwargs):
        super(A3, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('a3-119-841.yaml')
        self.fuel = 'POSF10289:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C1(ModelBase):
    def __init__(self, *args, **kwargs):
        super(C1, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c1-119-841.yaml')
        self.fuel = 'POSF11498:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1450)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C5(ModelBase):
    def __init__(self, *args, **kwargs):
        super(C5, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c5-119-843.yaml')
        self.fuel = 'POSF12345:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1375)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class JP10(ModelBase):
    def __init__(self, *args, **kwargs):
        super(JP10, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('jp10-120-841.yaml')
        self.fuel = 'C10H16:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1390)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class R1(ModelBase):
    def __init__(self, *args, **kwargs):
        super(R1, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('r1-119-841.yaml')
        self.fuel = 'POSF7688:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1375)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class R2(ModelBase):
    def __init__(self, *args, **kwargs):
        super(R2, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('r2-119-841.yaml')
        self.fuel = 'POSF5433:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1375)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class DME(ModelBase):
    def __init__(self, *args, **kwargs):
        super(DME, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('dme-propane-122-711.yaml')
        self.fuel = 'CH3OCH3:1.0'

class JetA(ModelBase):
    def __init__(self, *args, **kwargs):
        super(JetA, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('jetA-detailed-NOx-203-1589.yaml')
        self.fuel = 'POSF10325:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class Butane(ModelBase):
    def __init__(self, *args, **kwargs):
        super(Butane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('butane-230-2461.yaml')
        self.fuel = 'C4H10:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1390)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class TwoButonane(ModelBase):
    def __init__(self, *args, **kwargs):
        super(TwoButonane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path(
            '2-butonane-ch3coch2ch3-315-1803.yaml')
        self.fuel = 'C4H8O1-2:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1630)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class NHexanal(ModelBase):
    def __init__(self, *args, **kwargs):
        super(NHexanal, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('n-hexanal-482-5182.yaml')
        self.fuel = 'C6H14:1.0'


class Aramco(ModelBase):
    def __init__(self, *args, **kwargs):
        super(PlatinumAramco, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('aramco-493-2716.yaml')
        self.fuel = 'CH4:1.0, C3H8:1.0, C2H6:1.0'


class IsoButene(ModelBase):
    def __init__(self, *args, **kwargs):
        super(IsoButene, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('isobutene-ic4h8-493-2716.yaml')
        self.fuel = 'IC4H8:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)



class IsoPentanol(ModelBase):
    def __init__(self, *args, **kwargs):
        super(IsoPentanol, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('i-pentanol-511-3010.yaml')
        self.fuel = 'ic5h10oh:1.0'


class T124MCH(ModelBase):
    def __init__(self, *args, **kwargs):
        super(T124MCH, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('t124mch-533-3193.yaml')
        self.fuel = 'T124MCH:1.0'


class OneTwoDME(ModelBase):
    def __init__(self, *args, **kwargs):
        super(OneTwoDME, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('one-two-dme-570-2960.yaml')
        self.fuel = 'CH3OCH3:1.0'


class PropylAcetate(ModelBase):
    def __init__(self, *args, **kwargs):
        super(PropylAcetate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('propyl-acetate-628-4182.yaml')
        self.fuel = 'pa:1.0'


class NHeptane(ModelBase):
    def __init__(self, *args, **kwargs):
        super(NHeptane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('n-heptane-c7h16-654-4846.yaml')
        self.fuel = 'NC7H16:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class DEE(ModelBase):
    def __init__(self, *args, **kwargs):
        super(DEE, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('dee-746-3555.yaml')
        self.fuel = 'DEE:1.0'


class IsoOctane(ModelBase):  # Iso-Octane
    def __init__(self, *args, **kwargs):
        super(IsoOctane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('ic8-874-6864.yaml')
        self.fuel = 'IC8H18:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1450)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class Toluene(ModelBase):
    def __init__(self, *args, **kwargs):
        super(Toluene, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path("gasoline-surrogate-1389.yaml")
        self.fuel = "C6H5CH3:1.0"
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class GasolineSurrogate(ModelBase):
    def __init__(self, *args, **kwargs):
        super(GasolineSurrogate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path("gasoline-surrogate-1389.yaml")
        self.fuel = "C6H5CH3:1.0, NC7H16:1.0, IC8H18:1.0"


class ThreeMethylHeptane(ModelBase):
    """“Kinetic modeling of gasoline surrogate components and mixtures
under engine conditions | Elsevier Enhanced Reader.”
https://reader.elsevier.com/reader/sd/pii/S1540748910000787?token=7EE5B546D255AEA89A00CA8C8015063F3A98600E157AFBC19AB73BD38F1A5A81EE4B8F923AE3DF3629DC10661C6C81D2&originRegion=us-east-1&originCreation=20211027184033
(accessed Oct. 27, 2021).
    """
    def __init__(self, *args, **kwargs):
        super(ThreeMethylHeptane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path(
            '3-methylheptane-c8h18-3-1378-8143.yaml')
        self.fuel = 'c8h18-3:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class NHexadecane(ModelBase):
    """
    LNLL n-hexadecane
    """
    def __init__(self, *args, **kwargs):
        super(NHexadecane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('nhexadecane-2115-13341.yaml')
        self.fuel = 'nc16h34:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class NHexadecanePt(ModelBase):
    """
    LNLL n-hexadecane (same underlying file as NHexadecane, 2115 species /
    13341 reactions), re-paired with a case-corrected, genuinely
    catalytically-active copy of the classic Deutschmann Pt/CH4 surface
    mechanism (see PlatinumSmallLC) -- the original file's own bundled
    surface-* phases are inert against this file's lowercase species names
    (verified: 0/24, 0/132, 0/538 reactions touch a gas species).
    """
    def __init__(self, *args, **kwargs):
        super(NHexadecanePt, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('nhexadecane-pt-2115-13341-24.yaml')
        self.fuel = 'nc16h34:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C8_C18_Blends(ModelBase):
    """
    LNLL n-hexadecane
    """
    def __init__(self, *args, **kwargs):
        super(C8_C18_Blends, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('nhexadecane-2115-13341.yaml')
        self.fuel = 'nc16h34:1.0, nc8h18:1.0, nc12h26:1.0, nc10h22:1.0' # NHexadecane, NOctane, NDodecane
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylFiveDeconate(ModelBase):
    """
    LNLL methyl-5-deconate
    """
    def __init__(self, *args, **kwargs):
        super(MethylFiveDeconate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md5d-2649-10487.yaml')
        self.fuel = 'md5d:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylFiveDeconatePt(ModelBase):
    """
    LNLL methyl-5-deconate (same underlying file as MethylFiveDeconate,
    2649 species / 10487 reactions), re-paired with a case-corrected,
    genuinely catalytically-active copy of the classic Deutschmann Pt/CH4
    surface mechanism (see PlatinumSmallLC) -- the original file's own
    bundled surface-* phases are inert against this file's lowercase
    species names (verified: 0/24, 0/132, 0/538 reactions touch a gas
    species).
    """
    def __init__(self, *args, **kwargs):
        super(MethylFiveDeconatePt, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md5d-pt-2649-10487-24.yaml')
        self.fuel = 'md5d:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class IsoOctaneDetailed(ModelBase):  # Iso-Octane
    def __init__(self, *args, **kwargs):
        super(IsoOctaneDetailed, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('ic8-detailed-2768-11850.yaml')
        self.fuel = 'IC8H18:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1250)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylNineDeconate(ModelBase):
    """
    LNLL methyl-9-deconate
    """
    def __init__(self, *args, **kwargs):
        super(MethylNineDeconate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md9d-3298.yaml')
        self.fuel = 'md9d:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1250)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylDeconateNHeptane(ModelBase):
    """
    LNLL methyldeconate with nheptane
    """

    def __init__(self, *args, **kwargs):
        super(MethylDeconateNHeptane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md-nc7-3787-10264.yaml')
        self.fuel = 'md:1.0, nc7h16:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1250)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class TwoMethylnonadecane(ModelBase):
    """
    S.M. Sarathy, M. Mehl, C. K. Westbrook, W. J. Pitz,C. Togbe, P.
    Dagaut, H. Wang, M.A. Oehlschlaeger, U. Niemann, K. Seshadri,P.S.
    Veloo, C. Ji, F.N. Egolfopoulos, T. Lu Comprehensive chemical
    kinetic modeling of the oxidation of 2-methylalkanes from C7 to C20
    Combustion and Flame 2011
    """
    def __init__(self, *args, **kwargs):
        super(TwoMethylnonadecane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('mmc5-7171-38324.yaml')
        self.fuel = 'c20h42-2:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class TwoMethylnonadecanePt(ModelBase):
    """
    2-methylnonadecane (same underlying file as TwoMethylnonadecane, 7171
    species / 38324 reactions; Sarathy et al., Combust. Flame 2011),
    re-paired with a case-corrected, genuinely catalytically-active copy of
    the classic Deutschmann Pt/CH4 surface mechanism (see PlatinumSmallLC)
    -- the original file's own bundled surface-* phases are inert against
    this file's lowercase species names (verified: 0/24, 0/132, 0/538
    reactions touch a gas species).
    """
    def __init__(self, *args, **kwargs):
        super(TwoMethylnonadecanePt, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('mmc5-pt-7171-38324-24.yaml')
        self.fuel = 'c20h42-2:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class AmmoniaC3(ModelBase):
    """
    C3MechV4.0.1 C0_N sub-model (Computational Chemistry Consortium,
    Appl. Energy Combust. Sci. 24 (2025) 100385): NH3/H2 combustion with
    full NOx/N2O chemistry, 43 species / 311 reactions, official Cantera
    YAML distribution. Pair with the NickelCracker surface and the
    cracker_combustor network problem. Development/baseline scale of the
    C3Mech size ladder (AmmoniaC3Full is the 5,044-species end).
    """
    def __init__(self, *args, **kwargs):
        super(AmmoniaC3, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3-nh3-43-311.yaml')
        self.fuel = 'NH3:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 900)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class AmmoniaC3Full(ModelBase):
    """
    Full C3MechV4.0.1 (5,044 species / 22,161 reactions, official Cantera
    YAML) with the same embedded surface-nickel phase as AmmoniaC3.
    WARNING: Solution construction takes ~4.5 minutes and ~3.7 GB RAM on
    a laptop; intended for cluster performance runs (the marquee
    gas+surface network stress test).
    """
    def __init__(self, *args, **kwargs):
        super(AmmoniaC3Full, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3-nh3-5044-22161.yaml')
        self.fuel = 'NH3:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 900)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylDeconateNHeptanePt(ModelBase):
    """
    LLNL methyl decanoate (biodiesel/FAME surrogate) + n-heptane
    (diesel cetane surrogate) blend gas mechanism (same underlying
    file as MethylDeconateNHeptane, 3787 species / 10264 reactions),
    re-paired with a case-corrected, genuinely catalytically-active
    copy of the classic Deutschmann Pt/CH4 surface mechanism (see
    PlatinumSmallLC) -- the original file's own bundled surface-*
    phases are inert against this file's lowercase species names
    (verified: 0/24, 0/132, 0/538 reactions touch a gas species).
    Physically motivated as a biodiesel/diesel blend over a catalytic
    converter with EGR -- a realistic real-world combination, since
    biodiesel's fuel-bound oxygen tends to raise NOx relative to
    petrodiesel and EGR is a standard mitigation alongside catalytic
    aftertreatment. This mechanism's chemistry family (ester/aliphatic)
    was independently found (mechanism_scaling.py study, this project)
    to show the strongest measured preconditioner speed-up of any
    family tested at this species count (up to 36.35x), unlike
    aromatic mechanisms which stay flat (~1.7-2x) regardless of size.
    """
    def __init__(self, *args, **kwargs):
        super(MethylDeconateNHeptanePt, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md-nc7-pt-3787-10264-24.yaml')
        self.fuel = 'md:1.0, nc7h16:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1350)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class PtExhaustEdge(ModelBase):
    """
    Kreitz, Lott, Bae, Blondal, Angeli, Ulissi, Studt, Goldsmith,
    Deutschmann, "Detailed Microkinetics for the Oxidation of Exhaust
    Gas Emissions through Automated Mechanism Generation," ACS Catal.
    12 (2022) 11137-11151. Pre-reduction RMG "edge" gas phase (29
    species, chemically inert -- 0 gas-phase reactions, all reactivity
    is surface-catalyzed) paired with the PlatinumEdge surface (849
    species / 3736 reactions), the largest surface mechanism in this
    project. Defaults match the mechanism's own validated light-off
    conditions: lean CH4(1)/air, T=800 K. Pair with catalytic_batch_reactor
    (single reactor) or egr_catalytic_chain (adiabatic fixed-point,
    wall_u=0) -- see PlatinumEdge docstring for why walls/EGR tuning
    was not pursued for this mechanism.
    """
    def __init__(self, *args, **kwargs):
        super(PtExhaustEdge, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('pt-exhaust-edge-29-849.yaml')
        self.fuel = 'CH4(1):1.0'
        self.air = 'O2(6):1.0, N2:3.76'
        self.options["T"] = kwargs.get("T", 800)
        self.options["P"] = kwargs.get("P", ct.one_atm)
        self.options["phi"] = kwargs.get("phi", 0.4)


class EthylenePyrolysis(ModelBase):
    """
    K. Norinaga, O. Deutschmann Detailed kinetic modeling of gas-phase
    reactions in the chemical vapor deposition of carbon from light
    hydrocarbons Ind. Eng. Chem. Res. 2007. Pyrolysis mechanism (no
    oxidizer chemistry beyond trace O) for C2H4/C2H2/C3H6 feeds at CVI
    conditions; pair with the CarbonDeposition surface and the
    cvi_batch_reactor problem. Defaults follow the CVI operating window:
    T = 1273 K, P = 8 kPa, pure C2H4 charge.
    """
    def __init__(self, *args, **kwargs):
        super(EthylenePyrolysis, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('norinaga-245-827.yaml')
        self.fuel = 'C2H4:1.0'
        # default temperature and pressure for a fuel
        self.options["T"] = kwargs.get("T", 1273)
        self.options["P"] = kwargs.get("P", 8000.0)


# --- mechanism species-count scaling study (scripts/surf-journal/mechanism_scaling.py) ---
# These fill gaps in the species-count range and add aromatic-family data points to
# separate "mechanism size" from "mechanism chemistry family" as drivers of preconditioner
# speed-up. Fuel species were identified directly from each file's species list (not just
# the filename) so the fuel actually dominates the mechanism.

class Alkylaromatics(ModelBase):
    """
    LLNL Alkylaromatics v2.0 (ARAMCO 1.3 base + LLNL n-heptane + Metcalfe/Mehl
    toluene + Darcy/Nakamura n-propyl/n-butylbenzene submechanisms). Fuel set
    to toluene (C6H5CH3), the smallest available pure-aromatic data point.
    """
    def __init__(self, *args, **kwargs):
        super(Alkylaromatics, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('alkylaromatics-530.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class TwoMethylheptane(ModelBase):
    """
    Sarathy/Mehl/Westbrook/Pitz "Comprehensive chemical kinetic modeling of
    the oxidation of 2-methylalkanes from C7 to C20" (Combust. Flame 2011),
    high-temperature C7/C8 subset. Non-aromatic aliphatic data point between
    NHeptane (654sp) and IsoOctane (874sp).
    """
    def __init__(self, *args, **kwargs):
        super(TwoMethylheptane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('mmc7-707-5505.yaml')
        self.fuel = 'nc7h16:1.0'
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class Decane1468(ModelBase):
    """
    LLNL mechanism (models/isoprene-1468-9063.yaml). Fuel set to n-decane
    (NC10H22), the dominant well-characterized n-alkane in this file -- a
    non-aromatic data point filling the gap between Toluene/ThreeMethylHeptane
    (~1380sp) and NHexadecane (2115sp).
    """
    def __init__(self, *args, **kwargs):
        super(Decane1468, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('isoprene-1468-9063.yaml')
        self.fuel = 'NC10H22:1.0'
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromatic(ModelBase):
    """
    C3MechV3.3 (fuelmech.org, RWTH Aachen/PoliMi/NUI Galway/BIT consortium),
    fuel set to toluene (C6H5CH3) -- a large aromatic data point at nearly the
    same species count as MethylDeconateNHeptane (3787sp, non-aromatic ester),
    for a matched-size aromatic-vs-non-aromatic comparison.
    """
    def __init__(self, *args, **kwargs):
        super(C3MechAromatic, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3-mech-v3-3761-16522.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylNineDecenoateNHeptane(ModelBase):
    """
    LLNL methyl-9-decenoate + n-heptane biodiesel surrogate blend
    (models/md9dnc7-3299.yaml) -- distinct, larger file than the existing
    MethylDeconateNHeptane (md-nc7-3787-10264.yaml). Non-aromatic
    ester/aliphatic data point near the large end of the species range.
    """
    def __init__(self, *args, **kwargs):
        super(MethylNineDecenoateNHeptane, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('md9dnc7-3299.yaml')
        self.fuel = 'md9d:1.0, nc7h16:1.0'
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylButanoate(ModelBase):
    """
    LLNL methyl butanoate mechanism (Fisher, Pitz, Curran, Westbrook, Proc.
    Combust. Inst. 28, 2000) -- the classic first-generation biodiesel-
    surrogate mechanism. One transcription typo in the published thermo file
    (a missing "e" in one NASA-poly coefficient for species ic4h7oh) was
    fixed locally (mantissa rounded to preserve fixed-column width) before
    ck2yaml conversion. Fills the small end of the ester/biodiesel range,
    below PropylAcetate (628sp).
    """
    def __init__(self, *args, **kwargs):
        super(MethylButanoate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('methylbutanoate-264-1966.yaml')
        self.fuel = 'mb:1.0'
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticSmall(ModelBase):
    """C3MechV4.0.1 sub-model 3XO1 (C0-C6 + C5/C6 cyclics + PAH, HT-only),
    fuel set to toluene. Fills the aromatic gap near Alkylaromatics (530sp)."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticSmall, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-3xo1-1024.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticC7(ModelBase):
    """C3MechV4.0.1 sub-model 3XQ1 (C0-C7 + C5/C6 cyclics + PAH, HT-only),
    fuel set to toluene."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticC7, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-3xq1-1126.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticMid(ModelBase):
    """C3MechV4.0.1 sub-model 3XR9 (C0-C8+ + cyclics + DMC+EC + N + PAH,
    HT-only), fuel set to toluene. Fills the aromatic gap between Toluene
    (1389sp) and C3MechAromatic (3761sp)."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticMid, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-3xr9-1718.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticLarge(ModelBase):
    """C3MechV4.0.1 sub-model 4HU1 (C0-C6 + cyclics + PAH, LT-HT), fuel set
    to toluene. Second aromatic gap-filler between Toluene and
    C3MechAromatic, near NHexadecane's size (2115sp)."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticLarge, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-4hu1-2602.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticXL(ModelBase):
    """C3MechV4.0.1 sub-model 4HY1 (C0-C7 + cyclics + PAH, LT-HT), fuel set
    to toluene. Sits just below the existing C3MechAromatic (3761sp) point."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticXL, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-4hy1-3043.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class C3MechAromaticFull(ModelBase):
    """C3MechV4.0.1 full model, sub-model 4HZZ (C0-C8+ + cyclics + DMC+EC +
    N + PAH, LT-HT), fuel set to toluene. Largest aromatic data point,
    extending beyond the existing C3MechAromatic (3761sp)."""
    def __init__(self, *args, **kwargs):
        super(C3MechAromaticFull, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('c3mech-aromatic-4hzz-5044.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class MethylDecanoate(ModelBase):
    """
    LLNL standalone methyl decanoate mechanism (Herbinet, Pitz, Westbrook,
    2008), single-component (no n-heptane blend) -- distinct from the
    existing MethylFiveDeconate/MethylNineDeconate/MethylDeconateNHeptane
    blends already in the model set. One transcription typo in the
    published file (missing "e" in the Troe T*** parameter, "1.0000+100",
    appearing 7 times) was fixed locally before ck2yaml conversion.
    """
    def __init__(self, *args, **kwargs):
        super(MethylDecanoate, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('methyldecanoate-2878-9742.yaml')
        self.fuel = 'md:1.0'
        self.options["T"] = kwargs.get("T", 1300)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class JetSurF2(ModelBase):
    """
    JetSurF 2.0 (Sirjean, Dames, Sheen, et al., Stanford, 2010) -- JP-8/
    kerosene surrogate mechanism (n-dodecane through n-hexane blend) with a
    toluene + cresol/phenol submechanism. Fuel set to toluene (C6H5CH3), an
    independent aromatic data point (Stanford consortium lineage, unrelated
    to both the C3Mech RMG-generated truncation ladder and the LLNL
    gasoline-surrogate lineage already in the model set) -- was already
    present in the model set but unused by any study.
    """
    def __init__(self, *args, **kwargs):
        super(JetSurF2, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('jetsurf2.0-348-2163.yaml')
        self.fuel = 'C6H5CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class Narayanaswamy2010(ModelBase):
    """
    Narayanaswamy, Blanquart & Pitsch (2010), Combust. Flame 157, 1879-1898
    -- "a consistent chemical mechanism for oxidation of substituted
    aromatic species," built on Blanquart/Pepiot-Desjardins/Pitsch (2009)'s
    soot-precursor base. Toluene/styrene/ethylbenzene/xylene/
    1-methylnaphthalene fuel set; fuel here set to toluene (A1CH3, RMG-style
    naming). Independent Stanford/Caltech lineage, unrelated to C3Mech.
    """
    def __init__(self, *args, **kwargs):
        super(Narayanaswamy2010, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('Narayanaswamy-158-1049.yaml')
        self.fuel = 'A1CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class JinIndene2019(ModelBase):
    """
    Jin, Xing, Hao, et al. (2019, KAUST/Farooq group), Combust. Flame 206,
    1-20 -- indene pyrolysis mechanism, indenyl/fluorenyl/benzo-fluorenyl-
    class PAH growth chemistry. Fuel set to indene (C9H8). Independent
    KAUST lineage, unrelated to C3Mech.
    """
    def __init__(self, *args, **kwargs):
        super(JinIndene2019, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('jin-indene-379-2071.yaml')
        self.fuel = 'C9H8:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)


class Cai2019(ModelBase):
    """
    Cai, Ramalingam, Minwegen, Heufer & Pitsch (2019, RWTH Aachen) --
    n-heptane/iso-octane/toluene/ethanol gasoline surrogate mechanism. Fuel
    set to toluene (A1CH3, RMG-style naming), the mechanism's aromatic
    component. Independent RWTH lineage, unrelated to C3Mech.
    """
    def __init__(self, *args, **kwargs):
        super(Cai2019, self).__init__(*args, **kwargs)
        self.model = self.get_test_set_path('cai-2019-490-2081.yaml')
        self.fuel = 'A1CH3:1.0'
        self.options["T"] = kwargs.get("T", 1460)
        self.options["P"] = kwargs.get("P", ct.one_atm)

