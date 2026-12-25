import os
import sys
import time
import random
import datetime
import warnings
import numpy as np
import ruamel.yaml
import cantera as ct
from functools import wraps
from contextlib import contextmanager
from . import pinning
from .database_utils import *
import matplotlib.pyplot as plt
from traceback import format_exc

# Use appropriate backend
# change font
plt.rcParams['mathtext.fontset'] = 'cm'
plt.rcParams['mathtext.rm'] = 'serif'
plt.rcParams["font.family"] = 'serif'
plt.rcParams['font.size'] = 16


class ModelBase(object):
    def __init__(self, *args, **kwargs):
        self.model = None
        self.thermo_data = dict()
        self.options = dict()
        self.options.update(**kwargs)
        # setting defaults for all of the options
        self.options.setdefault("date", datetime.datetime.now().strftime("%X-%d-%m-%y"))
        self.options.setdefault("energy", "on")
        self.options.setdefault("verbose", False)
        self.options.setdefault("preconditioned", False)
        self.options.setdefault("threshold", 0)
        self.options.setdefault("moles", self.preconditioned)
        self.options.setdefault("database", None)
        self.options.setdefault("problems", [])
        self.options.setdefault("advance_kwargs", {})
        self.options.setdefault("enable_falloff", False) # true means not enabled
        self.options.setdefault("enable_thirdbody", False)
        # cross-reactor (connector) Jacobian terms: flow devices and walls couple
        # a reactor's Jacobian row to a neighboring reactor's state. False (the
        # historical default) keeps them skipped, matching prior benchmark data.
        self.options.setdefault("enable_flow_devices", False)
        self.options.setdefault("enable_walls", False)
        self.options.setdefault("enable_connector_composition_dependence", False)
        self.options.setdefault("enable_connector_pressure_composition_dependence", False)
        self.options.setdefault("fuel", None)
        self.options.setdefault("air", "O2:1.0, N2:3.76")
        self.options.setdefault("surface", None)
        self.options.setdefault("phi", 1)
        self.options.setdefault("prefix", "")
        self.options.setdefault("log", None)
        self.options.setdefault("remove_falloff", False)
        self.options.setdefault("remove_thirdbody", False)
        self.options.setdefault("gphase", "gas")
        # No problem in this package evaluates a transport property, but fitting
        # them is O(N^2) and happens eagerly inside ct.Solution: 15.7 s for the
        # 1389 species gasoline surrogate against 0.17 s without. Worse, only 8
        # of the 15 mechanisms in the performance campaign carry transport data
        # at all, so leaving it enabled made construction cost vary arbitrarily
        # between mechanisms instead of with their size. Forcing it off makes
        # every mechanism consistent; anything that truly needs transport must
        # ask for it explicitly.
        self.options.setdefault("transport_model", None)
        self.options.setdefault("sphase", "surface")
        self.options.setdefault("inert_surface", False)
        # set default to append surface fuel
        self.options.setdefault("append_surface_fuel", False)
        # number of reactors for n_reactors problem
        self.options.setdefault("nrs", 2)
        self.options.setdefault("series", True)
        self.options.setdefault("record_steps", 1) # take ten steps before recording
        self.options.setdefault("max_time_step", 1e5) # max time step is 10 seconds by default
        self.options.setdefault("max_steps", 100000) # max steps default 100000
        # runtype can be performance or analysis with the difference being that during
        # the performance run no stats are recorded and during the analysis run, all
        # stats are recorded.
        self.options.setdefault("runtype", "performance")
        self.options.setdefault("append_ss", True)
        self.options.setdefault("replace_reactions", True) # replace reactions of discarded types with generic reaction or skip them with False
        self.options.setdefault("use_icdb", False)
        self.options.setdefault("endtime", 0)
        self.options.setdefault("runsteps", 0)
        # adjust moles if preconditioned but not moles
        self.options["moles"] = self.preconditioned if self.preconditioned else self.options["moles"]
        # default temperature and pressure for a fuel
        self.options.setdefault("T", 1600)
        self.options.setdefault("P", ct.one_atm)
        # create file name
        # output data options
        self.classifiers = [self.__class__.__name__, self.options.get("prefix", ""), ]
        if self.preconditioned:
            cl_th = re.sub("[+]", "p", f"{self.threshold:.0e}")
            cl_th = re.sub("[-]", "m", cl_th)
            self.classifiers.append(cl_th)
        elif self.moles:
            self.classifiers.append("moles")
        else:
            self.classifiers.append("mass")
        if self.remove_thirdbody:
            self.classifiers.append("ntb")
        if self.remove_falloff:
            self.classifiers.append("nfo")
        if self.enable_thirdbody:
            self.classifiers.append("etb")
        if self.enable_falloff:
            self.classifiers.append("efo")
        if self.enable_flow_devices:
            self.classifiers.append("efd")
        if self.enable_walls:
            self.classifiers.append("ewl")
        if self.enable_connector_composition_dependence:
            self.classifiers.append("ecd")
        if self.enable_connector_pressure_composition_dependence:
            self.classifiers.append("epd")
        if self.replace_reactions and (self.remove_thirdbody or self.remove_falloff):
            self.classifiers.append('rep')
        # get directors for figures and data
        self.data_dir, self.fig_dir = self.get_directories(data_name=kwargs.get("out_dir", "data"))
        if self.database is not None:
            self.database = os.path.join(self.data_dir, self.database)
        # making directories
        if not os.path.isdir(self.data_dir):
            try:
                os.mkdir(self.data_dir)
                self.vprint(f"Making data directory: {self.data_dir}")
            except Exception as e:
                print(e)
        if not os.path.isdir(self.fig_dir):
            try:
                os.mkdir(self.fig_dir)
                self.vprint(f"Making data directory: {self.fig_dir}")
            except Exception as e:
                print(e)
        # dictionary for logging yaml
        self.yaml_data = {}
        # integration-only elapsed time; reset per run by the problem decorator
        self._integration_time = None
        # flag to stop extra modification
        self.not_modified = True
        self.surface = ""
        self.sphase = ""
        self.bphase = ""
        self.surfname = ""

    @property
    def remove_thirdbody(self):
        return self.options["remove_thirdbody"]

    @remove_thirdbody.setter
    def remove_thirdbody(self, value):
        self.not_modified = True
        self.options["remove_thirdbody"] = value

    @property
    def remove_falloff(self):
        return self.options["remove_falloff"]

    @remove_falloff.setter
    def remove_falloff(self, value):
        self.not_modified = True
        self.options["remove_falloff"] = value

    @property
    def runtype(self):
        return self.options["runtype"]

    @runtype.setter
    def runtype(self, value):
        self.options["runtype"] = value

    @property
    def date(self):
        return self.options["date"]

    @date.setter
    def date(self, value):
        self.options["date"] = value

    @property
    def verbose(self):
        return self.options["verbose"]

    @verbose.setter
    def verbose(self, value):
        self.options["verbose"] = value

    @property
    def energy(self):
        return self.options["energy"]

    @energy.setter
    def energy(self, value):
        self.options["energy"] = value

    @property
    def preconditioned(self):
        return self.options["preconditioned"]

    @preconditioned.setter
    def preconditioned(self, value):
        self.options["preconditioned"] = value

    @property
    def threshold(self):
        return self.options["threshold"]

    @threshold.setter
    def threshold(self, value):
        self.options["threshold"] = value

    @property
    def moles(self):
        return self.options["moles"]

    @moles.setter
    def moles(self, value):
        self.options["moles"] = value

    @property
    def database(self):
        return self.options["database"]

    @database.setter
    def database(self, value):
        self.options["database"] = value

    @property
    def problems(self):
        return self.options["problems"]

    @problems.setter
    def problems(self, value):
        self.options["problems"] = value

    @property
    def advance_kwargs(self):
        return self.options["advance_kwargs"]

    @advance_kwargs.setter
    def advance_kwargs(self, value):
        self.options["advance_kwargs"] = value

    @property
    def enable_falloff(self):
        return self.options["enable_falloff"]

    @enable_falloff.setter
    def enable_falloff(self, value):
        self.options["enable_falloff"] = value

    @property
    def enable_thirdbody(self):
        return self.options["enable_thirdbody"]

    @enable_thirdbody.setter
    def enable_thirdbody(self, value):
        self.options["enable_thirdbody"] = value

    @property
    def enable_flow_devices(self):
        return self.options["enable_flow_devices"]

    @enable_flow_devices.setter
    def enable_flow_devices(self, value):
        self.options["enable_flow_devices"] = value

    @property
    def enable_walls(self):
        return self.options["enable_walls"]

    @enable_walls.setter
    def enable_walls(self, value):
        self.options["enable_walls"] = value

    @property
    def enable_connector_composition_dependence(self):
        return self.options["enable_connector_composition_dependence"]

    @enable_connector_composition_dependence.setter
    def enable_connector_composition_dependence(self, value):
        self.options["enable_connector_composition_dependence"] = value

    @property
    def enable_connector_pressure_composition_dependence(self):
        return self.options["enable_connector_pressure_composition_dependence"]

    @enable_connector_pressure_composition_dependence.setter
    def enable_connector_pressure_composition_dependence(self, value):
        self.options["enable_connector_pressure_composition_dependence"] = value

    @property
    def fuel(self):
        return self.options["fuel"]

    @fuel.setter
    def fuel(self, value):
        self.options["fuel"] = value

    @property
    def air(self):
        return self.options["air"]

    @air.setter
    def air(self, value):
        self.options["air"] = value

    @property
    def phi(self):
        return self.options["phi"]

    @phi.setter
    def phi(self, value):
        self.options["phi"] = value

    @property
    def log(self):
        return self.options["log"]

    @log.setter
    def log(self, value):
        self.options["log"] = value

    @property
    def surface(self):
        return self.options["surface"]

    @surface.setter
    def surface(self, value):
        self.options["surface"] = value

    @property
    def gphase(self):
        return self.options["gphase"]

    @gphase.setter
    def gphase(self, value):
        self.options["gphase"] = value

    @property
    def transport_model(self):
        return self.options["transport_model"]

    @transport_model.setter
    def transport_model(self, value):
        self.options["transport_model"] = value

    @property
    def inert_surface(self):
        return self.options["inert_surface"]

    @inert_surface.setter
    def inert_surface(self, value):
        self.options["inert_surface"] = value

    @property
    def sphase(self):
        return self.options["sphase"]

    @sphase.setter
    def sphase(self, value):
        self.options["sphase"] = value

    @property
    def record_steps(self):
        return self.options["record_steps"]

    @record_steps.setter
    def record_steps(self, value):
        self.options["record_steps"] = value

    @property
    def max_time_step(self):
        return self.options["max_time_step"]

    @max_time_step.setter
    def max_time_step(self, value):
        self.options["max_time_step"] = value

    @property
    def max_steps(self):
        return self.options["max_steps"]

    @max_steps.setter
    def max_steps(self, value):
        self.options["max_steps"] = value

    @property
    def replace_reactions(self):
        return self.options["replace_reactions"]

    @replace_reactions.setter
    def replace_reactions(self, value):
        self.options["replace_reactions"] = value

    @property
    def use_icdb(self):
        return self.options["use_icdb"]

    @use_icdb.setter
    def use_icdb(self, value):
        self.options["use_icdb"] = value

    @property
    def endtime(self):
        return self.options["endtime"]

    @endtime.setter
    def endtime(self, value):
        self.options["endtime"] = value

    @property
    def runsteps(self):
        return self.options["runsteps"]

    @runsteps.setter
    def runsteps(self, value):
        self.options["runsteps"] = value

    @property
    def append_surface_fuel(self):
        return self.options["append_surface_fuel"]

    @append_surface_fuel.setter
    def append_surface_fuel(self, value):
        self.options["append_surface_fuel"] = value

    @property
    def nrs(self):
        return self.options["nrs"]

    @nrs.setter
    def nrs(self, value):
        self.options["nrs"] = value

    @property
    def series(self):
        return self.options["series"]

    @series.setter
    def series(self, value):
        self.options["series"] = value

    def __del__(self):
        if self.log and self.yaml_data:
            yaml = ruamel.yaml.YAML()
            self.yaml_file = "-".join(filter(None, self.classifiers + [str(random.randint(int(1e12), int(1e13)))])) + ".yaml"
            with open(os.path.join(self.data_dir, self.yaml_file), 'w') as f:
                yaml.dump(self.yaml_data, f)

    def modify_model(self):
        yaml = ruamel.yaml.YAML()
        model = self.model
        new_model = model.split(".")[0]
        new_model += "-ntb" if self.remove_thirdbody else ""
        new_model += "-nfo" if self.remove_falloff else ""
        if self.remove_thirdbody or self.remove_falloff:
            new_model += "-rep" if self.replace_reactions else ""
        new_model += ".yaml"
        self.model = new_model
        has_thirdbody = False
        has_falloff = False
        # check if model already exists
        if not os.path.isfile(self.model):
            # read in model
            with open(model, 'r') as f:
                data = yaml.load(f)
            # remove appropriate reactions
            reactions = []
            for k in data["reactions"]:
                if "type" in k.keys():
                    if k["type"] == "falloff" and self.remove_falloff:
                        has_falloff = True
                        if self.replace_reactions:
                            k["equation"] = re.sub(" [(]?[+][ ]?M[)]?", "", k["equation"])
                            k.pop("type", None)
                            k.pop("Troe", None)
                            k.pop("high-P-rate-constant", None)
                            k.pop("efficiencies", None)
                            k["rate-constant"] = k.pop("low-P-rate-constant")
                            reactions.append(k)
                    elif k["type"] == "three-body" and self.remove_thirdbody:
                        has_thirdbody = True
                        if self.replace_reactions:
                            k["equation"] = re.sub(" [(]?[+][ ]?M[)]?", "", k["equation"])
                            k.pop("type", None)
                            k.pop("efficiencies", None)
                            reactions.append(k)
                    else:
                        reactions.append(k)
            # if code is called with remove falloff or thirdbody but doesn't have them
            if has_thirdbody != self.remove_thirdbody:
                warnings.warn("Model does not have thirdbody reactions to remove, exiting.")
                sys.exit()
            elif has_falloff != self.remove_falloff:
                warnings.warn("Model does not have falloff reactions to remove, exiting.")
                sys.exit()
            # write new file
            data["reactions"] = ruamel.yaml.comments.CommentedSeq(reactions)
            with open(self.model, 'w') as f:
                data = yaml.dump(data, f)

    def get_directories(self, data_name="data", fig_name="figures"):
        cwd = os.getcwd()
        return os.path.join(cwd, data_name), os.path.join(cwd, fig_name)

    def get_test_set_path(self, model):
        return os.path.join(os.path.dirname(__file__), "models", model)

    def vprint(self, print_str):
        if self.verbose:
            print(print_str)

    def print_entry(self, entry, tab=""):
        for key in entry:
            subentry = entry[key]
            if isinstance(subentry, dict):
                print(tab+key+": ")
                self.print_entry(subentry, tab=tab+"\t")
            else:
                if isinstance(subentry, float) or isinstance(subentry, np.int64):
                    if subentry < 1e-2:
                        subentry = "{:0.2e}".format(subentry)
                    else:
                        subentry = "{:0.2f}".format(subentry)
                elif isinstance(subentry, int):
                    subentry = "{:d}".format(subentry)
                print(tab+"\t"+key+": "+subentry)

    def append_yaml(self, yamlName, run):
        yaml = ruamel.yaml.YAML()
        yaml.default_flow_style = False
        if os.path.isfile(yamlName):
            with open(yamlName, 'r') as f:
                previous = yaml.load(f)
            previous.update(run)
            with open(yamlName, 'w') as f:
                yaml.dump(previous, f)
        else:
            with open(yamlName, 'w') as f:
                ruamel_yaml.dump(run, f)

    def apply_numerical_options(self):
        """ Use this function to apply numerical configurations to the
            network
        """
        if self.preconditioned:
            self.precon = ct.AdaptivePreconditioner()
            self.precon.threshold = self.threshold
            # optional ILUT factorization controls; flow-coupled networks can
            # need a fuller factorization than the defaults (see the
            # cracker_combustor study)
            if self.options.get("ilut_fill_factor") is not None:
                self.precon.ilut_fill_factor = self.options["ilut_fill_factor"]
            if self.options.get("ilut_drop_tol") is not None:
                self.precon.ilut_drop_tol = self.options["ilut_drop_tol"]
            self.net.preconditioner = self.precon
            self.net.derivative_settings = {"skip-falloff": not self.enable_falloff,
                "skip-third-bodies": not self.enable_thirdbody,
                "skip-coverage-dependence": True, "skip-electrochemistry": True,
                "skip-flow-devices": not self.enable_flow_devices,
                "skip-walls": not self.enable_walls,
                "skip-connector-composition-dependence": not self.enable_connector_composition_dependence,
                "skip-connector-pressure-composition-dependence": not self.enable_connector_pressure_composition_dependence}
            # ReactorNet::setDerivativeSettings only reaches bulk reactors on
            # this Cantera build, and reactors hold internal clones of their
            # phases, so surface kinetics never receive the skips above; a
            # coverage-dependent surface mechanism then aborts the
            # preconditioned Jacobian. Set the internal interface-kinetics
            # clones directly through each ReactorSurface.
            for reac in getattr(self.net, "reactors", []):
                for rsurf in reac.surfaces:
                    try:
                        rsurf.phase.derivative_settings = {
                            "skip-coverage-dependence": True,
                            "skip-electrochemistry": True}
                    except Exception as e:
                        self.vprint(f"surface derivative settings not applied: {e}")
        self.net.initialize()

    def get_numerical_stats(self):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                stats = dict(self.net.solver_stats)
                # add other solver stats here if you want
                stats["time"] = self.net.time
                stats["preconditioned"] = self.preconditioned
                if self.preconditioned:
                    prec_mat = self.precon.matrix
                    eigvals = np.linalg.eigvals(prec_mat)
                    stats["condition"] = float(np.linalg.cond(prec_mat))
                    stats["logC"] = float(np.log10(stats["condition"]))
                    mv = np.amax(np.abs(np.log10(np.abs(prec_mat)[prec_mat != 0])))
                    stats["precision"] = float(mv)
                    stats["l2_norm"] = float(np.linalg.norm(prec_mat, 2))
                    stats["fro_norm"] = float(np.linalg.norm(prec_mat, 'fro'))
                    stats["determinant"] = float(np.linalg.det(prec_mat))
                    stats["min_eigenvalue"] = float(np.amin(eigvals))
                    stats["max_eigenvalue"] = float(np.amax(eigvals))
                    stats["threshold"] = self.precon.threshold
                    stats["nonzero_elements"] = np.count_nonzero(prec_mat!=0)
                    stats["total_elements"] = np.prod(prec_mat.shape)
            return stats
        except Exception as e:
            return {}

    def add_numerical_stats(self, arr=None, sid=0):
        stats = self.get_numerical_stats()
        stats_row = np.ndarray((1, len(stats)+1))
        stats_row[0, :] = np.array([sid,] + [ v for k, v in sorted(stats.items())])
        if arr is None:
            return stats_row
        else:
            return np.append(arr, stats_row, 0)

    def get_stats_keys(self):
        return sorted(list(self.get_numerical_stats().keys()))

    @property
    def integration_time(self):
        """ Wall time spent integrating during the most recent problem run.

            Drivers should read this instead of wrapping the problem call in
            their own timer: a timer on the outside also measures phase and
            network construction, which is the same work for every solver
            configuration and so only dilutes the ratio being measured.

            Raises if the last run never entered a timed region -- a "plot" or
            "analysis" run, or a failure during setup. Returning None there
            would let a caller write `null` into a results file or format it
            into a report, turning "this was never measured" into a datum;
            better to stop at the point the mistake is made. Use
            `integration_time_or_none` where absence is a legitimate answer.
        """
        if self._integration_time is None:
            raise RuntimeError(
                f"no integration was timed for runtype={self.runtype!r}: either "
                "the run failed before integration began, or this is a 'plot'/"
                "'analysis' run, which does not produce a reportable time")
        return self._integration_time

    @property
    def integration_time_or_none(self):
        """ As `integration_time`, but None instead of raising. """
        return self._integration_time

    @contextmanager
    def timed_integration(self):
        """ Time only the ReactorNet integration.

            Everything outside this region -- ct.Solution and ct.Interface
            construction, reactor construction, ReactorNet construction and
            initialize() -- is the same work no matter how the integration is
            solved, so counting it compresses every reported speed-up toward
            one. It is not a small correction: constructing a Solution runs an
            O(N^2) transport fit, which on the 874 species ic8 mechanism is
            over 90% of the wall time of a short preconditioned run.

            Elapsed time accumulates, so a problem may enter the region more
            than once (e.g. a staged network) and still report one total.
        """
        t0 = time.perf_counter()
        try:
            yield
        finally:
            self._integration_time = ((self._integration_time or 0.0)
                                      + time.perf_counter() - t0)

    def run_integration(self):
        """ Advance the network for a "steady" or "performance" run.

            Shared by every problem method; the bodies were byte-identical in
            all nine network problems, and keeping a single copy means the
            timed region cannot drift apart between problems.
        """
        with self.timed_integration():
            if self.runtype == "steady":
                self.net.advance_to_steady_state(atol=1e-6)
            elif self.runsteps != 0:
                for i in range(self.runsteps):
                    self.net.step()
            else:
                self.net.advance(self.sstime)

    def problem(func, *args, **kwargs):
        """ This is a decorator wrap simulations in common functions
        """
        @wraps(func)
        def wrapped(self, *args, **kwargs):
            # modify model if set to do so
            if (self.remove_falloff or self.remove_thirdbody) and self.not_modified:
                self.modify_model()
                self.not_modified = False
            # create run name for database
            self.curr_run = {func.__name__: {}}
            # try to create all database tables
            self.curr_name = "_".join(filter(None, self.classifiers + [func.__name__, ]))
            if self.database is not None:
                self.curr_name = self.curr_name.replace(".", "_")
                self.curr_name = self.curr_name.replace("+", "")
                create_all_tables(self.database)
            # get runtime information for these run types
            if self.runtype != "steady":
                # use steady state time unless an end time is specified
                if self.endtime == 0 and self.runsteps == 0:
                    ss_name = f"{self.__class__.__name__}"
                    ss_name += f"-{self.surfname}" if self.surface else ""
                    ss_name += f"-{func.__name__}"
                    ss_name += "-nfo" if self.remove_falloff else ""
                    ss_name += "-ntb" if self.remove_thirdbody else ""
                    if self.remove_thirdbody or self.remove_falloff:
                        ss_name += "-rep" if self.replace_reactions else ""
                    # add to the steady state time table
                    ss_res = get_steadystate_time(ss_name)
                    # change max time step to form steady state time
                    if ss_res is not None:
                        self.sstime = ss_res[0]
                    else:
                        raise Exception(f"No steady state time for {self.__class__.__name__}, {self.surfname}, {func.__name__}.")
                else:
                    self.sstime = self.endtime
            yaml_name = "-".join(filter(None, self.classifiers))
            if func.__name__ == self.n_reactors.__name__:
                yaml_name += "-series" if self.series else "-parallel"
            # run problem
            try:
                self._integration_time = None
                t0 = time.perf_counter()
                ret_val = func(self, *args, **kwargs)
                tf = time.perf_counter()
                # The reported runtime is the integration time alone; see
                # timed_integration() for why setup is excluded. Runtypes that
                # never enter a timed region ("plot", "analysis") fall back to
                # the total, which is all they ever reported anyway and is not
                # a number the paper uses.
                total_time = tf - t0
                runtime = (total_time if self._integration_time is None
                           else self._integration_time)
                setup_time = total_time - (self._integration_time or 0.0)
                if self.verbose:
                    spec = self.thermo_data["thermo"]["gas_species"]
                    print(f"{self.__class__.__name__}: {func.__name__}: {round(runtime, 8)} (setup {round(setup_time, 8)}) nspecies: {spec}")
            except Exception as e:
                print(self.__class__.__name__, func.__name__, e)
                self.exception = format_exc()
                if self.database is not None:
                    append_exception_table(self.curr_name, self.exception, self.database)
                if self.log:
                    self.curr_run[func.__name__].update({"exception":self.exception})
                    if yaml_name in self.yaml_data:
                        self.yaml_data[yaml_name].update(self.curr_run)
                    else:
                        self.yaml_data[yaml_name] = {}
                        self.yaml_data[yaml_name].update(self.curr_run)
                return False
            # add steady state to table
            if self.runtype == "steady" and self.options.get("append_ss", True):
                ss_name = f"{self.__class__.__name__}"
                ss_name += f"-{self.surfname}" if self.surface else ""
                ss_name += f"-{func.__name__}"
                ss_name += "-nfo" if self.remove_falloff else ""
                ss_name += "-ntb" if self.remove_thirdbody else ""
                if self.remove_thirdbody or self.remove_falloff:
                    ss_name += "-rep" if self.replace_reactions else ""
                append_steadystate_time_table(ss_name, self.net.time)
            # append runtime to runtime table
            elif self.database is not None:
                if self.runtype == "performance":
                    append_runtime_table(self.curr_name, round(runtime, 8), self.database)
                if self.runtype != "plot":
                    add_to_thermo_table(self.curr_name, self.thermo_data["thermo"], self.database)
            # update yaml data if log is specified
            if self.log:
                self.curr_run[func.__name__]["runtime"] = round(runtime, 8)
                # recorded so the split is auditable rather than implicit
                self.curr_run[func.__name__]["setup_time"] = round(setup_time, 8)
                self.curr_run[func.__name__]["total_time"] = round(total_time, 8)
                self.curr_run[func.__name__]["endtime"] = self.net.time
                self.curr_run[func.__name__]["nruns"] = 1
                self.curr_run[func.__name__]["runtype"] = self.options["runtype"]
                self.curr_run[func.__name__].update(self.thermo_data)
                stats = self.get_numerical_stats()
                for k in stats:
                    stats[k] = f"{stats[k]}"
                self.curr_run[func.__name__].update({"numerical":stats})
                self.curr_run[func.__name__].update({"config":self.options})
                # stored per run: a single-threaded claim is only as good as the
                # evidence sitting next to the number it qualifies
                self.curr_run[func.__name__].update(
                    {"threading": pinning.thread_report()})
                if yaml_name in self.yaml_data:
                    self.yaml_data[yaml_name].update(self.curr_run)
                else:
                    self.yaml_data[yaml_name] = {}
                    self.yaml_data[yaml_name].update(self.curr_run)
            return ret_val
        return wrapped

    @problem
    def network_combustor_exhaust(self, *args, **kwargs):
        """ This problem is meant to simulate a combustor that flows into some form
            of exhaust
        """
        # Create inlet to the combustor at atmospheric conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas1 = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas1.TP = get_ics_time(self.__class__.__name__+"_network_combustor_exhaust")
        else:
            gas1.TP = self.options.get("T"), self.options.get("P")
        gas1.set_equivalence_ratio(self.phi, self.fuel, self.air)
        inlet = ct.Reservoir(gas1)
        # create combustor
        combustor = ct.IdealGasMoleReactor(gas1) if self.moles else ct.IdealGasReactor(gas1)
        combustor.volume = 1.0
        # create exhaust
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas2 = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        gas2.TPX = gas1.T, ct.one_atm, self.air
        exhaust = ct.IdealGasConstPressureMoleReactor(gas2) if self.moles else ct.IdealGasConstPressureReactor(gas2)
        exhaust.volume = 1.0
        # Create a reservoir for the exhaust
        atmosphere = ct.Reservoir(gas2)
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas1.n_reactions,
            "gas_species": gas1.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas1.T, "P0": gas1.P, "V0": combustor.volume,
            "skip_falloff":not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody,
            "skip_flow_devices": not self.enable_flow_devices, "skip_walls": not self.enable_walls,
            "skip_connector_composition_dependence": not self.enable_connector_composition_dependence,
            "skip_connector_pressure_composition_dependence": not self.enable_connector_pressure_composition_dependence
            }})
        # Add surface data if it exists
        if self.surface:
            # create platinum surface
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas2])
            surf.TPX = gas2.T, gas2.P, self.surface
            rsurf = ct.ReactorSurface(surf, exhaust, A=2.0)
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":rsurf.area,})
        # setup mass flow controllers
        residence_time = 0.001
        inlet_mfc = ct.MassFlowController(inlet, combustor,
            mdot=combustor.mass / residence_time)
        outlet_mfc = ct.PressureController(combustor, exhaust, primary=inlet_mfc)
        outlet_mfc2 = ct.PressureController(exhaust, atmosphere, primary=outlet_mfc)
        # the simulation only contains one reactor
        self.net = ct.ReactorNet([combustor, exhaust])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        # apply numerical options
        self.apply_numerical_options()
        # add total number of variables
        self.thermo_data["thermo"].update({"n_vars": self.net.n_vars})
        # array for numerical_stats
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # try to run simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        elif self.runtype == "plot":
            # create plot categories
            products = []
            species = [combustor.component_name(i) for i in range(combustor.n_vars)]
            for prod in ["CO", "CO2", "H2O"]:
                if prod in species:
                    products.append(prod)
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
            comb_contents = fuels + products
            exhaust_gas_contents = fuels + products
            exhaust_contents = fuels + products + surfaces
            combust_idxs = [combustor.component_index(f) for f in comb_contents]
            exhaust_idxs = [exhaust.component_index(f) for f in exhaust_gas_contents]
            # NOTE: as of this Cantera build, a ReactorSurface attached to a
            # reactor is no longer part of the reactor's own state vector
            # (exhaust.n_vars / exhaust.component_index / exhaust.get_state
            # only cover the gas phase). The surface coverage species now
            # live on the ReactorSurface object itself (rsurf.n_vars /
            # .component_index / .get_state), even though ct.ReactorNet
            # still concatenates gas state followed by surface state
            # internally. So surface species must be looked up on rsurf,
            # not on exhaust.
            if self.surface:
                exhaust_surf_idxs = [rsurf.component_index(f) for f in surfaces]
            else:
                exhaust_surf_idxs = []
            surf_obj = rsurf if self.surface else None
            time = []
            comb_array = np.empty((len(combust_idxs), 0), dtype=float, order='C')
            exhaust_array = np.empty((len(exhaust_idxs) + len(exhaust_surf_idxs), 0), dtype=float, order='C')
            def append_row(r, idxs, arr, surf=None, surf_idxs=None):
                state = r.get_state()
                vals = [state[i] for i in idxs]
                if surf is not None and surf_idxs:
                    surf_state = surf.get_state()
                    vals += [surf_state[i] for i in surf_idxs]
                keep = np.transpose(np.array([vals]))
                return np.append(arr, keep, 1)
            comb_array = append_row(combustor, combust_idxs, comb_array)
            exhaust_array = append_row(exhaust, exhaust_idxs, exhaust_array, surf_obj, exhaust_surf_idxs)
            time.append(self.net.time)
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                # create plot data
                comb_array = append_row(combustor, combust_idxs, comb_array)
                exhaust_array = append_row(exhaust, exhaust_idxs, exhaust_array, surf_obj, exhaust_surf_idxs)
                time.append(self.net.time)
            # plot cax
            fig, cax = plt.subplots(1, 1)
            fig.tight_layout()
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(comb_contents):
                cax.plot(time, comb_array[i, :], label=name)
            # cax.set_title("Combustor")
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Amounts of selected species $[kmol]$")
            cax.legend()
            plt.subplots_adjust(bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}-combustor.pdf"))
            plt.close()
            # plot eax
            fig, eax = plt.subplots(1, 1)
            fig.tight_layout()
            eax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(exhaust_contents):
                eax.plot(time, exhaust_array[i, :], label=name)
            # eax.set_title("Exhaust")
            eax.set_xlabel("Time $[s]$")
            eax.set_ylabel("Amounts of selected species $[kmol]$")
            eax.legend(loc="center right")
            plt.subplots_adjust(left=0.15, bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}-exhaust.pdf"))
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def plug_flow_reactor(self, *args, **kwargs):
        # physical params
        area = 1
        vol = 1
        velocity = 15 # m / s
        # import the gas model and set the initial conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas.TP = get_ics_time(self.__class__.__name__+"_plug_flow_reactor")
        else:
            gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        # create a new reactor
        r = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
        r.volume = vol
        # catalyst area in one reactor
        mass_flow_rate = velocity * gas.density * area
        # create a reservoir to represent the reactor immediately upstream. Note
        # that the gas object is set already to the state of the upstream reactor
        upstream = ct.Reservoir(gas, name='upstream')
        # create a reservoir for the reactor to exhaust into. The composition of
        # this reservoir is irrelevant.
        downstream = ct.Reservoir(gas, name='downstream')
        # The mass flow rate into the reactor will be fixed by using a
        # MassFlowController object.
        m = ct.MassFlowController(upstream, r, mdot=mass_flow_rate)
        # We need an outlet to the downstream reservoir. This will determine the
        # pressure in the reactor. The value of K will only affect the transient
        # pressure difference.
        v = ct.PressureController(r, downstream, primary=m, K=1e-5)
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas.T, "P0": gas.P, "V0": r.volume,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        # Add surface data if it exists
        if self.surface:
            # import the surface model
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            if self.inert_surface:
                # Zero every surface reaction rate while keeping the coverage
                # equations. This is the control for attributing the surface's
                # effect on performance: it holds the number of equations fixed
                # and removes only their chemistry, so any difference against
                # the reacting case cannot be a dimension effect.
                surf.set_multiplier(0.0)
            rsurf = ct.ReactorSurface(surf, r, A=area)
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":rsurf.area, "inert_surface":bool(self.inert_surface),})
        self.net = ct.ReactorNet([r])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            # create plot categories
            products = []
            species = [r.component_name(i) for i in range(r.n_vars)]
            for prod in ["CO", "CO2", "H2O"]:
                if prod in species:
                    products.append(prod)
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
            comb_contents = fuels + products
            combust_idxs = [r.component_index(f) for f in comb_contents]
            # NOTE: as of this Cantera build, a ReactorSurface attached to a
            # reactor is no longer part of the reactor's own state vector
            # (r.n_vars / r.component_index / r.get_state only cover the gas
            # phase). The surface coverage species now live on the
            # ReactorSurface object itself (rsurf.n_vars / .component_index /
            # .get_state), even though ct.ReactorNet still concatenates gas
            # state followed by surface state internally. So surface species
            # must be looked up on rsurf, not on r.
            if self.surface:
                comb_contents += surfaces
                surf_idxs = [rsurf.component_index(f) for f in surfaces]
            else:
                surf_idxs = []
            surf_obj = rsurf if self.surface else None
            time = []
            comb_array = np.empty((len(comb_contents), 0), dtype=float, order='C')
            def append_row(r, idxs, arr, surf=None, surf_idxs=None):
                state = r.get_state()
                vals = [state[i] for i in idxs]
                if surf is not None and surf_idxs:
                    surf_state = surf.get_state()
                    vals += [surf_state[i] for i in surf_idxs]
                keep = np.transpose(np.array([vals]))
                return np.append(arr, keep, 1)
            comb_array = append_row(r, combust_idxs, comb_array, surf_obj, surf_idxs)
            time.append(self.net.time)
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                # create plot data
                comb_array = append_row(r, combust_idxs, comb_array, surf_obj, surf_idxs)
                time.append(self.net.time)
            # now plot data
            fig, cax = plt.subplots(1, 1)
            fig.tight_layout()
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(comb_contents):
                cax.plot(time, comb_array[i, :], label=name)
            # cax.set_title("PFR")
            cax.legend()
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Amounts of selected species $[kmol]$")
            plt.subplots_adjust(bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def well_stirred_reactor(self, *args, **kwargs):
        # import the gas model and set the initial conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas.TP = get_ics_time(self.__class__.__name__+"_well_stirred_reactor")
        else:
            gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        # create a new reactor
        r = ct.IdealGasMoleReactor(gas) if self.moles else ct.IdealGasReactor(gas)
        r.volume = 1
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas.T, "P0": gas.P, "V0": r.volume,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        # Add surface if it exists
        if self.surface:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            rsurf = ct.ReactorSurface(surf, r, A=2.0)
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":rsurf.area,})
        # create network
        self.net = ct.ReactorNet([r])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        # try to run simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            # create plot categories
            products = []
            species = [r.component_name(i) for i in range(r.n_vars)]
            for prod in ["CO", "CO2", "H2O"]:
                if prod in species:
                    products.append(prod)
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
            comb_contents = fuels + products
            combust_idxs = [r.component_index(f) for f in comb_contents]
            # NOTE: as of this Cantera build, a ReactorSurface attached to a
            # reactor is no longer part of the reactor's own state vector
            # (r.n_vars / r.component_index / r.get_state only cover the gas
            # phase). The surface coverage species now live on the
            # ReactorSurface object itself (rsurf.n_vars / .component_index /
            # .get_state), even though ct.ReactorNet still concatenates gas
            # state followed by surface state internally. So surface species
            # must be looked up on rsurf, not on r.
            if self.surface:
                comb_contents += surfaces
                surf_idxs = [rsurf.component_index(f) for f in surfaces]
            else:
                surf_idxs = []
            surf_obj = rsurf if self.surface else None
            time = []
            comb_array = np.empty((len(comb_contents), 0), dtype=float, order='C')
            def append_row(r, idxs, arr, surf=None, surf_idxs=None):
                state = r.get_state()
                vals = [state[i] for i in idxs]
                if surf is not None and surf_idxs:
                    surf_state = surf.get_state()
                    vals += [surf_state[i] for i in surf_idxs]
                keep = np.transpose(np.array([vals]))
                return np.append(arr, keep, 1)
            comb_array = append_row(r, combust_idxs, comb_array, surf_obj, surf_idxs)
            time.append(self.net.time)
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                # create plot data
                comb_array = append_row(r, combust_idxs, comb_array, surf_obj, surf_idxs)
                time.append(self.net.time)
            # now plot data
            fig, cax = plt.subplots(1, 1)
            fig.tight_layout()
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(comb_contents):
                cax.plot(time, comb_array[i, :], label=name)
            # cax.set_title("WSR")
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Amounts of selected species $[kmol]$")
            cax.legend()
            plt.subplots_adjust(bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            # run all steps
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def cvi_batch_reactor(self, *args, **kwargs):
        """ Constant-pressure batch reactor at chemical-vapor-infiltration
            conditions: a pure pyrolysis charge (self.fuel, no oxidizer) over
            a carbon-deposition surface that grows a bulk phase. Intended
            pairing is EthylenePyrolysis + CarbonDeposition (surface area
            A/V = 100 1/m). CVI reactors are externally heated, so pass
            energy="off" for the literature-standard isothermal idealization;
            the default energy="on" retains the energy equation. Surfaces
            with a bulk phase (self.bphase) are constructed with both
            adjacent phases so deposition reactions are retained.
        """
        # import the gas model and set the initial conditions; pyrolysis
        # feed, so composition comes from fuel alone (no equivalence ratio)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        gas.TPX = self.options.get("T"), self.options.get("P"), self.fuel
        # create a new constant-pressure reactor
        r = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
        r.volume = 1
        r.energy_enabled = self.energy == "on"
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": "",
            "phi": "", "T0": gas.T, "P0": gas.P, "V0": r.volume,
            "energy": self.energy,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        # Add surface if it exists
        bulk = None
        if self.surface:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if self.bphase:
                    bulk = ct.Solution(self.model, self.bphase)
                    surf = ct.Interface(self.model, self.sphase, [gas, bulk])
                else:
                    surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            rsurf = ct.ReactorSurface(surf, r, A=100.0 * r.volume)
            self.thermo_data["thermo"].update({"surface": self.surface,
                "surface_species": surf.n_species, "surface_reactions": surf.n_reactions,
                "surf_area": rsurf.area, "bulk_phase": self.bphase or ""})
        # create network
        self.net = ct.ReactorNet([r])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            # gas species to track: fuel + key pyrolysis/deposition markers
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            markers = [s for s in ["H2", "C2H2", "C4H6", "C6H6", "A2", "A4"]
                       if s in gas.species_names and s not in fuels]
            contents = fuels + markers
            gas_idxs = [r.component_index(f) for f in contents]
            # surface coverages live on the ReactorSurface component; the
            # deposition rate must come from the reactor-internal clones,
            # which are the objects the integrator actually updates
            if self.surface:
                surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
                surf_idxs = [rsurf.component_index(s) for s in surfaces]
                contents += surfaces
                if bulk is not None:
                    bulk_clone = rsurf.phase.adjacent[self.bphase]
            time = [self.net.time]
            history = np.empty((len(contents), 0), dtype=float, order='C')
            deposit = [0.0]  # kmol C(B) accumulated, trapezoidal in time
            def dep_rate():
                if self.surface and bulk is not None:
                    return rsurf.phase.get_net_production_rates(bulk_clone)[0] * rsurf.area
                return 0.0
            def append_row(arr):
                vals = [r.get_state()[i] for i in gas_idxs]
                if self.surface:
                    surf_state = rsurf.get_state()
                    vals += [surf_state[i] for i in surf_idxs]
                return np.append(arr, np.transpose(np.array([vals])), 1)
            history = append_row(history)
            last_rate = dep_rate()
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                rate = dep_rate()
                deposit.append(deposit[-1] + 0.5 * (rate + last_rate) * (self.net.time - time[-1]))
                last_rate = rate
                history = append_row(history)
                time.append(self.net.time)
            fig, (cax, dax) = plt.subplots(2, 1, sharex=True, figsize=(6, 7))
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0, 0))
            for i, name in enumerate(contents):
                cax.plot(time, history[i, :], label=name)
            cax.set_ylabel("Amounts $[kmol]$ / coverages")
            cax.legend(ncol=2, fontsize=8)
            dax.plot(time, deposit, color="k")
            dax.set_xlabel("Time $[s]$")
            dax.set_ylabel("Deposited carbon $[kmol]$")
            plt.tight_layout()
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
            plt.close(fig)
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def cracker_combustor(self, *args, **kwargs):
        """ Ammonia-energy reactor network: an isothermal Ni-catalyst NH3
            cracker (const-V mole reactor + NickelCracker surface) feeding an
            adiabatic NH3/H2 combustor (const-P mole reactor) with a separate
            stoichiometric air feed. The surface chemistry (N(s)/H(s) site
            blocking) sets the cracked-blend composition that controls the
            downstream combustion state and NO/N2O emissions. Pair with
            AmmoniaC3 / AmmoniaC3Full + NickelCracker.

            Design notes: the cracker is externally heated (energy_enabled
            False, T = self.T); the combustor keeps the energy equation and
            is initialized with hot air (1500 K) so the arriving blend
            ignites. Air mdot is conversion-invariant (NH3 + 0.75 O2
            regardless of cracking extent) and scales with 1/phi. One gas
            Solution is reused for every reactor/reservoir (they clone their
            contents on this Cantera build), which matters for the 5,044-
            species AmmoniaC3Full where each Solution build takes minutes.
            The combustor has two outlet PressureControllers, one per inflow
            primary, so total outflow tracks total inflow.
        """
        T_FEED, T_AIR, T_IGN = 800.0, 700.0, 1500.0
        V_CRACK, V_COMB, A_CAT = 1.0e-5, 4.0e-5, 2.5
        MDOT_NH3 = 2.0e-5  # kg/s -> ~80 ms cracker residence at 900 K
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        # stoichiometric air-to-NH3 mass ratio from mechanism MWs (phi scales)
        mw = {s: float(gas.molecular_weights[gas.species_index(s)]) for s in ("NH3", "O2", "N2")}
        mdot_air = 0.75 * (mw["O2"] + 3.76 * mw["N2"]) / mw["NH3"] * MDOT_NH3 / self.phi
        # NH3 feed reservoir and isothermal cracker with the Ni surface
        gas.TPX = T_FEED, self.options.get("P"), self.fuel
        inlet = ct.Reservoir(gas)
        gas.TP = self.options.get("T"), self.options.get("P")
        cracker = ct.IdealGasMoleReactor(gas) if self.moles else ct.IdealGasReactor(gas)
        cracker.volume = V_CRACK
        cracker.energy_enabled = False
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles,
            "gas_reactions": gas.n_reactions, "gas_species": gas.n_species,
            "fuel": self.fuel, "air": self.air, "phi": self.phi,
            "T0": gas.T, "P0": gas.P, "V0": cracker.volume,
            "T_feed": T_FEED, "T_air": T_AIR, "T_ignition": T_IGN,
            "mdot_fuel": MDOT_NH3, "mdot_air": mdot_air,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        if self.surface:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            rsurf = ct.ReactorSurface(surf, cracker, A=A_CAT)
            self.thermo_data["thermo"].update({"surface": self.surface,
                "surface_species": surf.n_species, "surface_reactions": surf.n_reactions,
                "surf_area": rsurf.area})
        # combustor initialized as hot air; exhaust reservoir; air-feed reservoir
        gas.TPX = T_IGN, self.options.get("P"), self.air
        combustor = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
        combustor.volume = V_COMB
        exhaust = ct.Reservoir(gas)
        gas.TPX = T_AIR, self.options.get("P"), self.air
        air_res = ct.Reservoir(gas)
        # flow devices: fuel MFC -> cracker -> PC -> combustor <- air MFC;
        # one outlet PC per inflow primary
        mfc_fuel = ct.MassFlowController(inlet, cracker, mdot=MDOT_NH3)
        pc_crack = ct.PressureController(cracker, combustor, primary=mfc_fuel, K=1e-6)
        mfc_air = ct.MassFlowController(air_res, combustor, mdot=mdot_air)
        # K=1e-6 on every PressureController: with the default K the
        # preconditioned network suffers nonlinear-convergence failures
        # (the K*(P1-P2) coupling is skipped in the approximate Jacobian)
        pc_out1 = ct.PressureController(combustor, exhaust, primary=pc_crack, K=1e-6)
        pc_out2 = ct.PressureController(combustor, exhaust, primary=mfc_air, K=1e-6)
        # create network
        self.net = ct.ReactorNet([cracker, combustor])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        self.thermo_data["thermo"].update({"n_vars": self.net.n_vars})
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            # cracked fraction from cracker mole fractions (pure-NH3 feed CSTR)
            def conversion():
                x = cracker.phase["NH3"].X[0]
                return (1.0 - x) / (1.0 + x)
            def sample():
                row = [conversion(), combustor.T,
                       combustor.phase["NO"].X[0] * 1e6,
                       combustor.phase["N2O"].X[0] * 1e6]
                if self.surface:
                    row += [rsurf.phase["N(S)"].coverages[0],
                            rsurf.phase["H(S)"].coverages[0],
                            rsurf.phase["NI(S)"].coverages[0]]
                return row
            time, rows = [self.net.time], [sample()]
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                time.append(self.net.time)
                rows.append(sample())
            data = np.array(rows).T
            fig, (cax, dax) = plt.subplots(2, 1, sharex=True, figsize=(6, 7))
            cax.plot(time, data[0], label="NH3 conversion")
            if self.surface:
                for i, lbl in enumerate(["N(S)", "H(S)", "NI(S)"]):
                    cax.plot(time, data[4 + i], "--", label=f"$\\theta$ {lbl}")
            cax.set_ylabel("Cracker conversion / coverages")
            cax.legend(fontsize=8)
            dax.plot(time, data[1], "k", label="T combustor [K]")
            dax.set_xlabel("Time $[s]$")
            dax.set_ylabel("Combustor T $[K]$")
            eax = dax.twinx()
            eax.plot(time, data[2], "r", label="NO [ppm]")
            eax.plot(time, data[3], "r:", label="N2O [ppm]")
            eax.set_ylabel("NO, N2O $[ppm]$", color="r")
            h1, l1 = dax.get_legend_handles_labels()
            h2, l2 = eax.get_legend_handles_labels()
            dax.legend(h1 + h2, l1 + l2, fontsize=8, loc="center right")
            plt.tight_layout()
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
            plt.close(fig)
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def catalytic_batch_reactor(self, *args, **kwargs):
        """ Constant-pressure closed batch reactor for catalyst-dominated
            ignition studies where the surface -- not the gas phase --
            carries most or all of the reacting chemistry (e.g. mechanisms
            with few/no homogeneous gas-phase reactions, such as
            PtExhaustEdge's 0-reaction gas phase). Reactor volume and
            catalyst area are both configurable via kwargs (unlike
            well_stirred_reactor's fixed V=1/A=2.0, which assumes a
            homogeneous-combustion-dominated regime) so the
            surface-to-volume ratio can be tuned to the mechanism's own
            turnover rate; a mismatched ratio can mean the difference
            between light-off in seconds and no light-off at all.

            kwargs: volume (m^3, default 2.0e-5), area (m^2, default 2.5).
        """
        V = kwargs.get("volume", 2.0e-5)
        A = kwargs.get("area", 2.5)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        r = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
        r.volume = V
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas.T, "P0": gas.P, "V0": r.volume,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        if self.surface:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            rsurf = ct.ReactorSurface(surf, r, A=A)
            self.thermo_data["thermo"].update({"surface": self.surface,
                "surface_species": surf.n_species, "surface_reactions": surf.n_reactions,
                "surf_area": rsurf.area})
        # create network
        self.net = ct.ReactorNet([r])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            fuel_name = self.fuel.split(":")[0].strip()
            products = [p for p in ["CO2(2)", "H2O(3)", "CO(5)", "CO2", "H2O", "CO"] if p in gas.species_names]
            species = [fuel_name] + products
            time, rows = [self.net.time], [[r.T] + [r.phase[s].X[0] for s in species]]
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                time.append(self.net.time)
                rows.append([r.T] + [r.phase[s].X[0] for s in species])
            data = np.array(rows).T
            fig, (tax, cax) = plt.subplots(2, 1, sharex=True, figsize=(6, 7))
            tax.plot(time, data[0], "k")
            tax.set_ylabel("Reactor T $[K]$")
            for i, name in enumerate(species):
                cax.plot(time, data[i + 1], label=name)
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Mole fraction")
            cax.legend(fontsize=8)
            plt.tight_layout()
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
            plt.close(fig)
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def egr_catalytic_chain(self, *args, **kwargs):
        """ N-stage catalytic reactor chain with exhaust-gas recirculation
            (EGR) and optional per-stage heat loss to an ambient/coolant
            reservoir. The last stage's exhaust partially recycles back to
            the first stage's inlet via a plain Reactor->Reactor flow
            device, forming the network's first CYCLIC flow topology (every
            other network problem in this module -- network_combustor_exhaust,
            network_afterburner, n_reactors, cracker_combustor -- is
            feed-forward). Each stage also carries its own ct.Wall to a
            shared ambient Reservoir (skip-walls / WallBase::addHeatRateJacobian
            is wired into apply_numerical_options's derivative_settings but,
            before this problem, no method in this module ever constructed a
            ct.Wall).

            Designed and tuned around Hydrogen + PlatinumMedium (the
            embedded 'surface-large' phase used by PlatinumLarge is
            non-catalytic for hydrogen-10-28.yaml -- verified: 2 reactions,
            none touching a gas species -- so PlatinumLarge must NOT be used
            here; PlatinumSmall is the most complete option (14 reactions,
            11 touching gas species) but was not the surface this problem's
            tuning was validated against). Also usable, with wall_u=0 and
            rescaled mdot_fresh/a_cat, for a PtExhaustEdge + PlatinumEdge
            adiabatic fixed-point demonstration -- do not attempt walls with
            that mechanism: even 6x weaker cooling than the H2/Pt nominal
            tuning fully quenched it (the reactor's thermal time constant is
            far shorter than that mechanism's ~10 s catalytic ignition
            induction delay).

            kwargs: n_stages (default self.nrs), egr_ratio (0-1, fraction of
            stage-1's total inlet flow that is recycled exhaust, default
            0.20), wall_u (W/m^2/K, default 30.0; set 0 for an adiabatic
            chain), wall_a (m^2 per stage, default 10.0), t_ambient (K,
            default 500.0), mdot_fresh (kg/s, default 4.0), v_stage (m^3,
            default 2.0e-5), a_cat (m^2 per stage, default 2.5),
            cold_downstream (bool, default False).

            cold_downstream: by default every stage is initialized with the
            same fresh fuel/air charge, which is fine when ignition delay is
            comparable to or longer than the per-stage residence time (the
            flow genuinely couples stages together before any of them
            ignites alone -- true for the H2/Pt case this problem was
            originally tuned against). For a mechanism whose gas-phase
            ignition delay is much SHORTER than the residence time, that
            initialization is a modeling artifact: every stage autoignites
            its own pre-loaded charge independently, and the flow network
            never gets a chance to matter -- N stages becomes physically
            equivalent to 1. Set cold_downstream=True to initialize only
            stage 1 with the fresh mixture; stages 2..N start unreactive
            (self.air at t_ambient, no fuel), matching the same convention
            n_reactors already uses ("reactors 2..n initialized to 300 K
            air"). Downstream stages then only heat up and react once
            genuinely reached by flow from upstream -- a real light-off
            front propagating through the chain over multiple residence
            times, rather than N independent flash-ignitions.
        """
        n_stages = int(kwargs.get("n_stages", self.nrs))
        egr_ratio = kwargs.get("egr_ratio", 0.20)
        wall_u = kwargs.get("wall_u", 30.0)
        wall_a = kwargs.get("wall_a", 10.0)
        t_ambient = kwargs.get("t_ambient", 500.0)
        mdot_fresh = kwargs.get("mdot_fresh", 4.0)
        v_stage = kwargs.get("v_stage", 2.0e-5)
        a_cat = kwargs.get("a_cat", 2.5)
        cold_downstream = kwargs.get("cold_downstream", False)
        mdot_recycle = egr_ratio * mdot_fresh / (1.0 - egr_ratio) if (n_stages > 1 and egr_ratio > 0.0) else 0.0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        fresh_res = ct.Reservoir(gas)
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles,
            "gas_reactions": gas.n_reactions, "gas_species": gas.n_species,
            "fuel": self.fuel, "air": self.air, "phi": self.phi,
            "T0": gas.T, "P0": gas.P, "V0": v_stage,
            "n_stages": n_stages, "egr_ratio": egr_ratio, "mdot_fresh": mdot_fresh,
            "mdot_recycle": mdot_recycle, "wall_u": wall_u, "wall_a": wall_a,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        # build all stages (and their surfaces) before wiring any flow devices
        stages, rsurfs = [], []
        for i in range(n_stages):
            if cold_downstream and i > 0:
                gas.TPX = t_ambient, self.options.get("P"), self.air
            else:
                gas.TP = self.options.get("T"), self.options.get("P")
                gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
            stage = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
            stage.volume = v_stage
            stages.append(stage)
            if self.surface:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    surf = ct.Interface(self.model, self.sphase, [gas])
                surf.TPX = gas.T, gas.P, self.surface
                rsurfs.append(ct.ReactorSurface(surf, stage, A=a_cat))
        if self.surface:
            self.thermo_data["thermo"].update({"surface": self.surface,
                "surface_species": rsurfs[0].phase.n_species,
                "surface_reactions": rsurfs[0].phase.n_reactions,
                "surf_area": a_cat})
        exhaust = ct.Reservoir(gas)
        # optional per-stage heat loss to a shared ambient/coolant reservoir
        if wall_u > 0 and wall_a > 0:
            gas.TPX = t_ambient, self.options.get("P"), self.air
            ambient = ct.Reservoir(gas)
            for stage in stages:
                ct.Wall(stage, ambient, U=wall_u, A=wall_a)
        # flow wiring: two parallel lineages (fresh-derived, recycle-derived)
        # chained stage-to-stage as PressureController primaries, mirroring
        # cracker_combustor's validated 'one outlet device per inflow
        # primary' pattern; K=1e-6 throughout for preconditioner robustness
        mfc_fresh = ct.MassFlowController(fresh_res, stages[0], mdot=mdot_fresh)
        mfc_recycle = ct.MassFlowController(stages[-1], stages[0], mdot=mdot_recycle) if mdot_recycle > 0 else None
        primary_a, primary_b = mfc_fresh, mfc_recycle
        for i in range(n_stages - 1):
            primary_a = ct.PressureController(stages[i], stages[i + 1], primary=primary_a, K=1e-6)
            if primary_b is not None:
                primary_b = ct.PressureController(stages[i], stages[i + 1], primary=primary_b, K=1e-6)
        ct.PressureController(stages[-1], exhaust, primary=primary_a, K=1e-6)
        # create network
        self.net = ct.ReactorNet(stages)
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        self.thermo_data["thermo"].update({"n_vars": self.net.n_vars})
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            fuel_name = self.fuel.split(":")[0].strip()
            def sample():
                row = []
                for stage in stages:
                    row += [stage.T, stage.phase[fuel_name].X[0]]
                return row
            time, rows = [self.net.time], [sample()]
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                time.append(self.net.time)
                rows.append(sample())
            data = np.array(rows).T
            fig, (tax, cax) = plt.subplots(2, 1, sharex=True, figsize=(6, 7))
            for i in range(n_stages):
                tax.plot(time, data[2 * i], label=f"stage {i + 1}")
            tax.set_ylabel("Stage T $[K]$")
            tax.legend(fontsize=8, ncol=min(n_stages, 4))
            for i in range(n_stages):
                cax.plot(time, data[2 * i + 1], label=f"stage {i + 1}")
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel(f"{fuel_name} mole fraction")
            cax.legend(fontsize=8, ncol=min(n_stages, 4))
            # ignition is typically many orders of magnitude faster than the
            # requested endtime; symlog keeps the fast transient visible
            # instead of compressing it into a single vertical line at t=0
            cax.set_xscale("symlog", linthresh=max(time[1], 1e-6) if len(time) > 1 else 1e-6)
            plt.tight_layout()
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
            plt.close(fig)
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def network_afterburner(self, *args, **kwargs):
        """ This problem is meant to simulate a combustor that flows into some form
            of exhaust
        """
        # Create inlet to the combustor at atmospheric conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas1 = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas1.TP = get_ics_time(self.__class__.__name__+"_network_combustor_exhaust")
        else:
            gas1.TP = self.options.get("T"), self.options.get("P")
        gas1.set_equivalence_ratio(self.phi, self.fuel, self.air)
        inlet = ct.Reservoir(gas1)
        # create combustor
        combustor = ct.IdealGasConstPressureMoleReactor(gas1) if self.moles else ct.IdealGasReactor(gas1)
        combustor.volume = 1.0
        afterburner = ct.IdealGasConstPressureMoleReactor(gas1) if self.moles else ct.IdealGasConstPressureReactor(gas1)
        afterburner.volume = 1.0
        # Create a reservoir for the afterburner
        atmosphere = ct.Reservoir(gas1)
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas1.n_reactions,
            "gas_species": gas1.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas1.T, "P0": gas1.P, "V0": combustor.volume,
            "skip_falloff":not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody,
            "skip_flow_devices": not self.enable_flow_devices, "skip_walls": not self.enable_walls,
            "skip_connector_composition_dependence": not self.enable_connector_composition_dependence,
            "skip_connector_pressure_composition_dependence": not self.enable_connector_pressure_composition_dependence
            }})
        # Add surface data if it exists
        if self.surface:
            # create platinum surface
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas1])
            surf.TPX = gas1.T, gas1.P, self.surface
            rsurf = ct.ReactorSurface(surf, afterburner, A=2.0)
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":rsurf.area,})
        # setup mass flow controllers
        residence_time = 0.05
        inlet_mfc = ct.MassFlowController(inlet, combustor,
            mdot=combustor.mass / residence_time)
        afterburn_mfc = ct.MassFlowController(inlet, afterburner,
            mdot=afterburner.mass / residence_time)
        outlet_mfc = ct.PressureController(combustor, afterburner, primary=inlet_mfc)
        outlet_mfc2 = ct.PressureController(afterburner, atmosphere, primary=outlet_mfc)
        # the simulation only contains one reactor
        self.net = ct.ReactorNet([combustor, afterburner])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        # apply numerical options
        self.apply_numerical_options()
        # add total number of variables
        self.thermo_data["thermo"].update({"n_vars": self.net.n_vars})
        # array for numerical_stats
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # try to run simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        elif self.runtype == "plot":
            # create plot categories
            products = []
            species = [combustor.component_name(i) for i in range(combustor.n_vars)]
            for prod in ["CO", "CO2", "H2O"]:
                if prod in species:
                    products.append(prod)
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
            comb_contents = fuels + products
            afterburner_contents = fuels + products + surfaces
            combust_idxs = [combustor.component_index(f) for f in comb_contents]
            afterburner_idxs = [afterburner.component_index(f) for f in afterburner_contents]
            time = []
            comb_array = np.empty((len(combust_idxs), 0), dtype=float, order='C')
            afterburner_array = np.empty((len(afterburner_idxs), 0), dtype=float, order='C')
            def append_row(r, idxs, arr):
                state = r.get_state()
                keep = np.transpose(np.array([[state[i] for i in idxs ]]))
                return np.append(arr, keep, 1)
            comb_array = append_row(combustor, combust_idxs, comb_array)
            afterburner_array = append_row(afterburner, afterburner_idxs, afterburner_array)
            time.append(self.net.time)
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                # create plot data
                comb_array = append_row(combustor, combust_idxs, comb_array)
                afterburner_array = append_row(afterburner, afterburner_idxs, afterburner_array)
                time.append(self.net.time)
            # plot cax
            fig, cax = plt.subplots(1, 1)
            fig.tight_layout()
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(comb_contents):
                cax.plot(time, comb_array[i, :], label=name)
            # cax.set_title("Combustor")
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Amounts of selected species $[kmol]$")
            cax.legend()
            plt.subplots_adjust(bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}-combustor.pdf"))
            plt.close()
            # plot eax
            fig, eax = plt.subplots(1, 1)
            fig.tight_layout()
            eax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(afterburner_contents):
                eax.plot(time, afterburner_array[i, :], label=name)
            # eax.set_title("Exhaust")
            eax.set_xlabel("Time $[s]$")
            eax.set_ylabel("Amounts of selected species $[kmol]$")
            eax.legend()
            plt.subplots_adjust(left=0.15, bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}-exhaust.pdf"))
        else:
            raise Exception("Invalid runtype specified.")

    @problem
    def jacobian_timer(self, *args, **kwargs):
        # physical params
        area = 1
        vol = 1
        velocity = 15 # m / s
        # import the gas model and set the initial conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas.TP = get_ics_time(self.__class__.__name__+"_plug_flow_reactor")
        else:
            gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        # create a new reactor
        r = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
        r.volume = vol
        # catalyst area in one reactor
        mass_flow_rate = velocity * gas.density * area
        # create a reservoir to represent the reactor immediately upstream. Note
        # that the gas object is set already to the state of the upstream reactor
        upstream = ct.Reservoir(gas, name='upstream')
        # create a reservoir for the reactor to exhaust into. The composition of
        # this reservoir is irrelevant.
        downstream = ct.Reservoir(gas, name='downstream')
        # The mass flow rate into the reactor will be fixed by using a
        # MassFlowController object.
        m = ct.MassFlowController(upstream, r, mdot=mass_flow_rate)
        # We need an outlet to the downstream reservoir. This will determine the
        # pressure in the reactor. The value of K will only affect the transient
        # pressure difference.
        v = ct.PressureController(r, downstream, primary=m, K=1e-5)
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas.T, "P0": gas.P, "V0": r.volume,
            "skip_falloff": not self.enable_falloff, "skip_thirdbody": not self.enable_thirdbody
            }})
        # Add surface data if it exists
        if self.surface:
            # import the surface model
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            if self.inert_surface:
                # Zero every surface reaction rate while keeping the coverage
                # equations. This is the control for attributing the surface's
                # effect on performance: it holds the number of equations fixed
                # and removes only their chemistry, so any difference against
                # the reacting case cannot be a dimension effect.
                surf.set_multiplier(0.0)
            rsurf = ct.ReactorSurface(surf, r, A=area)
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":rsurf.area, "inert_surface":bool(self.inert_surface),})
        self.net = ct.ReactorNet([r])
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype == "steady":
            pass
        elif self.runtype == "performance":
            # not a network integration, but the same rule applies: time the
            # repeated Jacobian evaluations, not the phase/reactor setup
            with self.timed_integration():
                for i in range(100):
                    r.jacobian
        elif self.runtype == "plot":
            pass
        elif self.runtype == "analysis":
            pass
        else:
            raise Exception("Invalid runtype specified.")

    def __call__(self):
        # run all three problems
        pass

    def get_method_by_name(self, name):
        if name == "network_combustor_exhaust":
            return self.network_combustor_exhaust
        elif name == "network_afterburner":
            return self.network_afterburner
        elif name == "plug_flow_reactor":
            return self.plug_flow_reactor
        elif name == "well_stirred_reactor":
            return self.well_stirred_reactor
        elif name == "n_reactors":
            return self.n_reactors
        elif name == "cvi_batch_reactor":
            return self.cvi_batch_reactor
        elif name == "cracker_combustor":
            return self.cracker_combustor
        elif name == "catalytic_batch_reactor":
            return self.catalytic_batch_reactor
        elif name == "egr_catalytic_chain":
            return self.egr_catalytic_chain
        else:
            raise Exception("Invalid problem given.")

    @problem
    def n_reactors(self, *args, **kwargs):
        # physical params
        area = 1
        vol = 1
        velocity = 15 # m / s
        # lists for parameters
        reactors = []
        # create phase objects
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas.TP = get_ics_time(self.__class__.__name__+"_plug_flow_reactor")
        else:
            gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        # catalyst area in one reactor
        mass_flow_rate = velocity * gas.density * area
        # Setup thermo data dictionary
        self.thermo_data.update({"thermo": {"model": self.model.split("/")[-1], "moles": self.moles, "gas_reactions": gas.n_reactions,
            "gas_species": gas.n_species, "fuel": self.fuel, "air": self.air,
            "phi": self.phi, "T0": gas.T, "P0": gas.P, "V0": vol,
            "skip_falloff": not self.enable_falloff,
            "skip_thirdbody": not self.enable_thirdbody,
            "skip_flow_devices": not self.enable_flow_devices,
            "skip_walls": not self.enable_walls,
            "skip_connector_composition_dependence": not self.enable_connector_composition_dependence,
            "skip_connector_pressure_composition_dependence": not self.enable_connector_pressure_composition_dependence,
            "n_reactors":self.nrs, "series": self.series
            }})
        # surf phase
        if self.surface:
            # import the surface model
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            self.thermo_data["thermo"].update({"surface":self.surface,
                "surface_species":surf.n_species, "surface_reactions":surf.n_reactions,
                "surf_area":area})
        # create reservoirs
        # create a reservoir to represent the reactor immediately upstream. Note
        # that the gas object is set already to the state of the upstream reactor
        upstream = ct.Reservoir(gas, name='upstream')
        # create a reservoir for the reactor to exhaust into. The composition of
        # this reservoir is irrelevant.
        downstream = ct.Reservoir(gas, name='downstream')
        # loop over desired number of reactors
        for i in range(self.nrs):
            if self.series and i == 1:
                gas.TPX = 300, ct.one_atm, self.air
            # create a new reactor
            r = ct.IdealGasConstPressureMoleReactor(gas) if self.moles else ct.IdealGasConstPressureReactor(gas)
            r.volume = vol
            reactors.append(r)
        # in series all reactors flow into each other, in parallel, they solve the same
        # problem
        if self.series:
            # The mass flow rate into the reactor will be fixed by using a
            # MassFlowController object.
            m = ct.MassFlowController(upstream, reactors[0], mdot=mass_flow_rate)
            for i in range(self.nrs-1):
                # We need an outlet to the downstream reservoir. This will determine the
                # pressure in the reactor. The value of K will only affect the transient
                # pressure difference.
                v = ct.PressureController(reactors[i], reactors[i+1], primary=m, K=1e-5)
            v = ct.PressureController(reactors[-1], downstream, primary=m, K=1e-5)
        else:
            for r in reactors:
                m = ct.MassFlowController(upstream, r, mdot=mass_flow_rate)
                v = ct.PressureController(r, downstream, primary=m, K=1e-5)
        # Add surface data if it exists
        if self.surface:
            for r in reactors:
                rsurf = ct.ReactorSurface(surf, r, A=area)
        self.net = ct.ReactorNet(reactors)
        self.net.max_time_step = self.max_time_step
        self.net.max_steps = int(self.max_steps)
        self.apply_numerical_options()
        # get connection if analysis
        if self.runtype == "analysis":
            stats = self.add_numerical_stats()
            stats_keys = ["id",] + self.get_stats_keys()
            sid = 0
        # advance the simulation
        if self.runtype in ("steady", "performance"):
            self.run_integration()
        elif self.runtype == "plot":
            # create plot categories
            r = reactors[0]
            products = []
            species = [r.component_name(i) for i in range(r.n_vars)]
            for prod in ["CO", "CO2", "H2O"]:
                if prod in species:
                    products.append(prod)
            fuels = [f.split(":")[0].strip() for f in self.fuel.split(",")]
            surfaces = [s.split(":")[0].strip() for s in self.surface.split(",")]
            comb_contents = fuels + products + surfaces
            combust_idxs = [r.component_index(f) for f in comb_contents]
            time = []
            comb_array = np.empty((len(combust_idxs), 0), dtype=float, order='C')
            def append_row(r, idxs, arr):
                state = r.get_state()
                keep = np.transpose(np.array([[state[i] for i in idxs ]]))
                return np.append(arr, keep, 1)
            comb_array = append_row(r, combust_idxs, comb_array)
            time.append(self.net.time)
            while (self.sstime > self.net.time):
                for i in range(self.record_steps):
                    self.net.step()
                    if self.sstime < self.net.time:
                        break
                # create plot data
                comb_array = append_row(r, combust_idxs, comb_array)
                time.append(self.net.time)
            # now plot data
            fig, cax = plt.subplots(1, 1)
            fig.tight_layout()
            cax.ticklabel_format(axis='both', style='sci', scilimits=(0,0))
            for i, name in enumerate(comb_contents):
                cax.plot(time, comb_array[i, :], label=name)
            # cax.set_title("PFR")
            cax.set_xlabel("Time $[s]$")
            cax.set_ylabel("Amounts of selected species $[kmol]$")
            cax.legend()
            plt.subplots_adjust(bottom=0.15)
            plt.savefig(os.path.join(self.fig_dir, f"{self.curr_name}.pdf"))
        elif self.runtype == "analysis":
            if self.database is None:
                raise Exception("No database file for analysis run.")
            if self.runsteps != 0:
                for i in range(1, self.runsteps + 1, 1):
                    self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
            else:
                while (self.sstime > self.net.time):
                    for i in range(1, self.record_steps + 1, 1):
                        self.net.step()
                    sid += i
                    stats = self.add_numerical_stats(stats, sid)
                add_analysis_stats(self.curr_name, stats, stats_keys, self.database)
        else:
            raise Exception("Invalid runtype specified.")

    @classmethod
    def create_initial_conditions(cls):
        curr_model = cls(runtype="steady", use_icdb=False, moles=True)
        fcns = [curr_model.well_stirred_reactor, curr_model.plug_flow_reactor, curr_model.network_combustor_exhaust]
        temperatures = list(range(600, 1700, 100))[::-1]
        opts = [(T, P * ct.one_atm) for T in temperatures for P in range(1, 10)]
        found = {}
        for f in fcns:
            found[f.__name__] = False
            for T, P in opts:
                try:
                    if not f(T=T, P=P):
                        raise Exception("Failed")
                    name = cls.__name__+"_"+f.__name__
                    append_initial_conds_table(name, T, P)
                    print(f"Success:{cls.__name__}: {f.__name__} ({T}, {P}).")
                    found[f.__name__] = True
                    break
                except Exception as e:
                    print(f"Failed:{cls.__name__}: {f.__name__} ({T}, {P}).")
        for k, v in found.items():
            if not v:
                warnings.warn(f"{cls.__name__}:{k} not conditions found.")

    def randomized_state_threshold(self):
        # physical params
        area = 1
        vol = 1
        velocity = 15 # m / s
        # import the gas model and set the initial conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        if self.use_icdb:
            gas.TP = get_ics_time(self.__class__.__name__+"_plug_flow_reactor")
        else:
            gas.TP = self.options.get("T"), self.options.get("P")
        gas.set_equivalence_ratio(self.phi, self.fuel, self.air)
        gas.equilibrate("HP")
        # create a new reactor
        r = ct.IdealGasConstPressureMoleReactor(gas)
        initial_state = r.state
        # make randomized state
        random.seed(time.time())
        max_moles = np.amax(initial_state[1:])
        omag = np.ceil(abs(np.log(max_moles)))
        rn = lambda x: random.random() / (10 ** random.randint(0, 16))
        rrst = [rn(i) for i in range(r.n_vars-1)]
        r.state = [initial_state[0],] + rrst
        r.volume = vol
        # print(r.state)
        # catalyst area in one reactor
        mass_flow_rate = velocity * gas.density * area
        # create a reservoir to represent the reactor immediately upstream. Note
        # that the gas object is set already to the state of the upstream reactor
        upstream = ct.Reservoir(gas, name='upstream')
        # create a reservoir for the reactor to exhaust into. The composition of
        # this reservoir is irrelevant.
        downstream = ct.Reservoir(gas, name='downstream')
        # The mass flow rate into the reactor will be fixed by using a
        # MassFlowController object.
        m = ct.MassFlowController(upstream, r, mdot=mass_flow_rate)
        # We need an outlet to the downstream reservoir. This will determine the
        # pressure in the reactor. The value of K will only affect the transient
        # pressure difference.
        v = ct.PressureController(r, downstream, primary=m, K=1e-5)
        # Add surface data if it exists
        if self.surface:
            # import the surface model
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf.TPX = gas.T, gas.P, self.surface
            rsurf = ct.ReactorSurface(surf, r, A=area)
        # setup network
        self.net = ct.ReactorNet([r])
        self.precon = ct.AdaptivePreconditioner()
        self.precon.threshold = 0
        self.net.preconditioner = self.precon
        self.net.derivative_settings = {"skip-falloff": not self.enable_falloff,
                "skip-third-bodies": not self.enable_thirdbody,
                "skip-coverage-dependence": True, "skip-electrochemistry": True,
                "skip-flow-devices": not self.enable_flow_devices,
                "skip-walls": not self.enable_walls,
                "skip-connector-composition-dependence": not self.enable_connector_composition_dependence,
                "skip-connector-pressure-composition-dependence": not self.enable_connector_pressure_composition_dependence}
        self.net.max_time_step = 1e-16
        self.net.initialize()
        self.net.step()
        # information of interest
        prec_mat = self.precon.matrix
        # loop through threshold range
        conds = []
        thresholds = []
        for i in range(0, 19):
            th = 10**(-i) if i > 0 else 0
            pmat = np.copy(prec_mat)
            # prune
            for j in range(r.n_vars):
                for k in range(r.n_vars):
                    if j != k and pmat[j, k] < th:
                        pmat[j, k] = 0
            cond = float(np.linalg.cond(pmat))
            # add to lists
            conds.append(cond)
            thresholds.append(th)
        data = list(zip(conds, thresholds))
        data.sort()
        return data[0]

    def nspecies(self, *args, **kwargs):
        # import the gas model and set the initial conditions
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(self.model, self.gphase, transport_model=self.transport_model)
        # Add surface if it exists
        if self.surface != "":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(self.model, self.sphase, [gas])
            surf_spec = surf.n_species
        else:
            surf_spec = 0
        return gas.n_species + surf_spec

    @classmethod
    def print_model_information(cls, *args, **kwargs):
        # import the gas model and set the initial conditions
        curr_model = cls()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gas = ct.Solution(curr_model.model, curr_model.gphase,
                              transport_model=curr_model.transport_model)
        print(cls.__name__)
        print(f"\nReactants: {curr_model.fuel}, {curr_model.air}, Phi: {curr_model.phi}")
        print(f"Gas phase: Species: {gas.n_species}, Reactions: {gas.n_reactions}")
        # Add surface if it exists
        if curr_model.surface != "":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                surf = ct.Interface(curr_model.model, curr_model.sphase, [gas])
            print(f"\nSurface Reactants: {curr_model.surface}")
            print(f"Surface phase: Species: {surf.n_species}, Reactions: {surf.n_reactions}")
            print(f"Total: Species: {gas.n_species + surf.n_species}, Reactions: {surf.n_reactions + gas.n_reactions}")
            rlen = surf.n_reactions + gas.n_reactions
            data = {"Surface": surf.n_reactions}
        else:
            print(f"\nTotal: Species: {gas.n_species}, Reactions: {gas.n_reactions}")
            rlen = gas.n_reactions
            data = {}
        print(f"\nReaction Breakdown:")
        R = ct.Reaction.list_from_file(curr_model.model, gas)
        for reaction in R:
            curr_type = reaction.reaction_type
            if curr_type in data:
                data[curr_type] += 1
            else:
                data[curr_type] = 1
        for k, v in data.items():
            print(f"{k}: {v}, {v/rlen*100: .2f}%")
        print("\n")

    def add_surface(self, surf_obj):
        self.surfname = surf_obj.__class__.__name__
        if self.append_surface_fuel and surf_obj.fuel:
            if surf_obj.fuel in self.fuel:
                pass
            else:
                fuel_name = surf_obj.fuel.split(":")[0].strip()
                lower_fuel_name = fuel_name.lower()
                fuel_regex = r"\s+" + "".join([f"[{i}]"for i in fuel_name]) + r"\s+"
                lower_regex = r"\s+" + "".join([f"[{i}]"for i in lower_fuel_name]) + r"\s+"
                with open(self.model, "r") as f:
                    content = f.read()
                if re.search(fuel_regex, content):
                    self.fuel = f"{self.fuel}, {surf_obj.fuel}"
                elif re.search(lower_fuel_name, content):
                    self.fuel = f"{self.fuel}, {surf_obj.fuel.lower()}"
                else:
                    print(f"{self.__class__.__name__}: surf fuel not found in model.")
        self.surface = surf_obj.surface
        self.sphase = surf_obj.sphase
        self.bphase = getattr(surf_obj, "bphase", None)
        self.classifiers = self.classifiers[:2] + [self.surfname,] + self.classifiers[2:]
