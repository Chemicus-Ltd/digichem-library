# General imports.
from pathlib import Path
import pwd
import os
import csv
import numpy
import math
from scipy import signal
import itertools
from typing import Union
from cclib.parser.data import ccData
import periodictable

from digilib.config import Digilib_options
from digilib.exception.base import Digichem_exception
from digilib.result.orbital import Molecular_orbital_list,\
    Beta_orbital
from digilib.result.metadata import Metadata
from digilib.result.result import Result_set
from digilib.result.atom import Atom_list
from digilib.result.tdm import Transition_dipole_moment
from digilib.result.excited_state import Excited_state_list
from digilib.result.energy import Energies
from digilib.result.ground_state import Ground_state
from digilib.result.soc import SOC_list
from digilib.result.dipole_moment import Dipole_moment
from digilib.result.vibration import Vibrations_list
from digilib.result.emission import Relaxed_excited_state
from digilib.result.nmr import NMR_shielding, NMR_spin_couplings_list, NMR_list
from digilib.result.alignment.base import Minimal, Alignment
import digilib.log


# NOTE: This is a repeat of the list in util to avoid circular import nonsense.
custom_parsing_formats = [
    "sir",
    "sij",
    "yaml",
    "json"
]

class Parser_abc():
    """ABC for all parsers."""

    # A dictionary of recognised auxiliary file types.
    INPUT_FILE_TYPES = {}

    data: Union[ccData, None]
    "A data object that we will populate with raw results."
    results: Union[Result_set, None]
    "A result set object that we'll populate with results."
    options: Digilib_options
    "Config options."
    metadata_defaults: dict
    "Manually provided overrides for metadata. These will only be applied if values cannot be parsed."
    #atom_defaults: Union["Digichem_coords_ABC",None]
    atom_defaults: object
    "Manually provided overrides for atom data. These will only be applied if values cannot be parsed."
    profile_file: Path
    "Path to a profile.csv file to parse from."


    def __init__(
        self, *,
        raw_data = None,
        options,
        ornt = None,
        ornt_args = (),
        metadata_defaults = None,
        atom_defaults = None,
        profile_file = None,
        mol_name = None,
        **auxiliary_files
    ):
        """
        Top level constructor for calculation parsers.
        """
        self.data = raw_data
        self.results = None
        self.options = options
        self.mol_name = mol_name

        # The alignment method (if given explicitly).
        self.ornt = ornt
        self.ornt_args = ornt_args
        
        self.metadata_defaults = metadata_defaults if metadata_defaults is not None else {}
        self.atom_defaults = atom_defaults
        
        # Save the profiling file.
        self.profile_file = profile_file

        # Also save our aux files, stripping None.
        self.auxiliary_files = {name: aux_file for name,aux_file in auxiliary_files.items() if aux_file is not None}
        
        # Parse (if we haven't already).
        try:
            if self.data is None:
                self.parse()
        except Exception:
            raise Digichem_exception("Error parsing calculation result '{}'".format(self.description))
    
    @property
    def name(self):
        """
        Short name to describe this calculation result.
        """
        return self.mol_name or "Parser"
    
    @property
    def description(self):
        """
        A name/path that describes the file(s) being parsed, used for error messages etc.
        """
        return self.mol_name or "Parser"

    def parse(self):
        """
        Extract results from our output files.
        """
        self._parse()
    
        # Make any final adjustments.
        self.post_parse()
    
    def _parse(self):
        """
        Extract results from our output files.
        """
        raise NotImplementedError("Implement in subclass")
        
    @classmethod
    def get_current_username(self):
        """
        Get the username of the currently logged in user.
        
        :returns: The username as a string, or None if the username could not be determined.
        """
        # Based on https://stackoverflow.com/questions/842059/is-there-a-portable-way-to-get-the-current-username-in-python
        try:
            return pwd.getpwuid(os.getuid()).pw_name
        
        except Exception as e:
            return None
    
    def post_parse(self):
        """
        Perform any required operations after line-by-line parsing.
        """
        # Add any user supplied defaults.
        metadata = self.metadata_defaults.copy()
        metadata.update(self.data.metadata)
        self.data.metadata = metadata

        if not self.data.metadata.get('user', None):
            # Add our username, if we don't currently have one.
            # TODO: It would probably be better if we used the name of the user who owns the output file, rather than the current user...
            self.data.metadata['user'] = self.get_current_username()

        # Add profiling data.
        try:
            self.parse_profile_file()
        
        except Exception:
            if self.profile_file and self.profile_file.exists():
                digilib.log.get_logger().warning("Could not parse profile.csv file; profiling data will be unavailable", exc_info=True)
            
            else:
                pass

        # If we're missing geometry info, and we have some defaults, apply those.
        if self.atom_defaults is not None and hasattr(self.atom_defaults, 'atoms'):
            atomcoords_length = 0
            if len(self.data.atomcoords) > 0:
                atomcoords_length = len(self.data.atomcoords[0])

            if self.data.atomnos is None or self.data.atomcoords is None or len(self.data.atomnos) != atomcoords_length:
                digilib.log.get_logger().warning("Atom data is missing from parsed data, using supplied atom_defaults instead")
                atomnos = []
                atomcoords = []
                for atom in self.atom_defaults.atoms:
                    atomnos.append(periodictable.elements.symbol(atom['atom']).number)
                    atomcoords.append([atom['x'], atom['y'], atom['z']])

                self.data.atomnos = atomnos
                self.data.atomcoords = [atomcoords]
    
    def parse_profile_file(self):
        """
        """
        # Real calculations can end up with millions of rows, which is far too much data to handle.
        # We will need to downsample if we have too many data points.
        # First work out how many rows there are.
        try:
            with open(self.profile_file, "rb") as profile_file:
                lines = sum(1 for _ in profile_file) -1 # Remove 1 line for the header.
        
        except FileNotFoundError:
            # This is ok
            return

        if lines < 2:
            return

        max_lines  = self.options.parse['profiling_rows']
        factor = math.ceil(lines / max_lines)
        
        with open(self.profile_file) as profile_file:
            reader = csv.reader(profile_file)

            # Get the header.
            headers = next(reader)

            # Check headers match.
            if (headers[0] == "Duration / s" and 
               headers[1] == "Memory Used (Real) / bytes" and
               headers[2] == "Memory Used (Real) / %" and
               headers[3] == "Memory Available  (Real) / bytes" and
               headers[4] == "Memory Available (Real) / %" and
               headers[9] == "CPU Usage / %" and
               headers[15] == "Output Directory Available / bytes" and
               headers[17] == "Scratch Directory Used / bytes" and
               headers[18] == "Scratch Directory Available / bytes"
            ):
                column_map = {
                    "duration": 0,
                    "memory_used": 1,
                    "memory_used_percent": 2,
                    "memory_available": 3,
                    "memory_available_percent": 4,
                    "cpu_used": 9,
                    "output_available": 15,
                    "scratch_used": 17,
                    "scratch_available": 18
                }
            
            elif (headers[0] == "Duration / s" and 
               headers[1] == "Memory Used (Real) / bytes" and
               headers[2] == "Memory Used (Real) / %" and
               headers[3] == "Memory Available  (Real) / bytes" and
               headers[4] == "Memory Available (Real) / %" and
               headers[9] == "CPU Usage / %" and
               headers[15] == "Output Directory Available / bytes" and
               headers[17] == "Scratch Directory Available / bytes"
            ):
                column_map = {
                    "duration": 0,
                    "memory_used": 1,
                    "memory_used_percent": 2,
                    "memory_available": 3,
                    "memory_available_percent": 4,
                    "cpu_used": 9,
                    "output_available": 15,
                    "scratch_available": 17
                }
            
            else:
                raise Digichem_exception("wrong headers found in profile.csv file")
            
            # Then the body.
            # TODO: Reading the entire file is not ideal...
            data = numpy.genfromtxt(
                profile_file,
                delimiter=',',
                # TODO: use something better.
                filling_values = "0"
            )

        # We'll keep:
        # - duration
        # - memory used
        # - memory used %
        # - memory available
        # - memory available %
        # - cpu used
        # - output space
        # - scratch space
        new_data = numpy.zeros((math.ceil(lines / factor), len(column_map)))

        # Now decimate.
        for i, k in enumerate(column_map.values()):
            if factor > 1:
                new_data[:, i] = signal.decimate(data[:, k], factor)
            else:
                new_data[:, i] = data[:, k]
        
        
        self.data.metadata['performance'] = {
            key: new_data[:, index] for index, key in enumerate(column_map)
        }
            
    def process_all(self):
        """
        Get all the Result set objects produced by this parser.
        
        :param options: A Digichem options nested dictionary containing options to control parsing.
        :return: A list of the populated result sets.
        """
        self.process()
        return [self.results]
    
    def process(self):
        """
        Get a Result set object from this parser.
        
        :param options: A Digichem options nested dictionary containing options to control parsing.
        :return: The populated result set.
        """
        # Get our result set.
        self.results = Result_set(
            _id = self.data._id,
            metadata = Metadata.from_parser(self),
            aux = self.data._aux if hasattr(self.data, '_aux') else None
        )
        
        if self.ornt is not None:
            alignment_class = Alignment.from_class_handle(self.ornt)

        else:
            alignment_class = Alignment.from_class_handle(self.options['alignment']) if self.options['alignment'] is not None else Minimal
        
        # First get our list of MOs (because we need them for excited states too.)
        self.results.orbitals = Molecular_orbital_list.from_parser(self)
        self.results.beta_orbitals = Molecular_orbital_list.from_parser(self, cls = Beta_orbital)
        
        # Assign total levels.
        self.results.orbitals.assign_total_level(self.results.beta_orbitals)
        
        # Our alignment orientation data.
        self.results.atoms = alignment_class.from_parser(self, *(self.ornt_args if self.ornt else ()))
        self.results.raw_atoms = Atom_list.from_parser(self)
        
        # TEDM and TMDM.
        self.results.transition_dipole_moments = Transition_dipole_moment.from_parser(self)
        
        # Excited states.
        self.results.excited_states = Excited_state_list.from_parser(self)
        
        # Energies.
        self.results.energies = Energies.from_parser(self)
        
        # Our ground state.
        self.results.ground_state = Ground_state.from_parser(self)
        
        # And a similar list but also including the ground.
        self.results.energy_states = Excited_state_list()
        self.results.energy_states.append(self.results.ground_state)
        self.results.energy_states.extend(self.results.excited_states)
        
        # SOC.
        self.results.soc = SOC_list.from_parser(self)
        
        # PDM
        self.results.pdm = Dipole_moment.from_parser(self)
        
        # Frequencies.
        self.results.vibrations = Vibrations_list.from_parser(self)
        
        # NMR.
        self.results.nmr_shieldings = NMR_shielding.dict_from_parser(self)
        self.results.nmr_couplings = NMR_spin_couplings_list.from_parser(self)
        self.results.nmr = NMR_list.from_parser(self)
        
        # Finally, try and set emission.
        self.results.emission.vertical, self.results.emission.adiabatic = Relaxed_excited_state.guess_from_results(self.results)
        
        # Return the populated result set for convenience.
        return self.results

    @classmethod
    def au_to_debye(self, au):
        """
        Convert a dipole moment in au to debye.
        """
        return au * 2.541746473
    
    @classmethod
    def bohr_to_angstrom(self, bohr_distance):
        """
        Convert a length in bohr to angstrom.
        """
        return bohr_distance * 0.529177210903


class File_parser_abc(Parser_abc):
    """ABC for all parsers."""
    
    def __init__(self, *log_files, raw_data = None, metadata_defaults = None, **auxiliary_files):
        """
        Top level constructor for calculation parsers.
        
        :param log_files: A list of output file to analyse/parse. The first log_file given will be used for naming purposes.
        """
        # Set our name.
        self.log_file_paths = self.sort_log_files([Path(log_file) for log_file in log_files if log_file is not None])

        # Panic if we have no logs.
        if len(self.log_file_paths) == 0:
            raise Digichem_exception("Cannot parse calculation output; no available log files. Are you sure the given path is a log file or directory containing log files?")
        
        super().__init__(raw_data=raw_data, metadata_defaults = metadata_defaults, **auxiliary_files)
    
    @classmethod
    def from_logs(self, *log_files, hints = None, options, **kwargs):
        """
        Intelligent constructor that will attempt to guess the location of files from a given log file(s).
        
        :param given_log_files: Output file(s) to parse or a directory of output files to parse.
        """
        # Have a look for aux. files.
        auxiliary_files = {}

        basename = log_files[0].name if len(log_files) > 0 else ""
        
        for hint in itertools.chain(log_files, hints if hints is not None else []):
            auxiliary_files.update(self.find_auxiliary_files(hint, basename))
            
        # Finally, update our auxiliary_files with kwargs, so any user specified aux files take precedence.
        auxiliary_files.update(kwargs)
        
        return self(*log_files, options = options, **auxiliary_files)
    
    @classmethod
    def find_auxiliary_files(self, hint, basename):
        """
        Find auxiliary files from a given hint.
        
        :param hint: A path to a file to use as a hint to find additional files.
        :returns: A dictionary of found aux files.
        """
        hint = Path(hint)
        
        # Now have a look for aux. input files, which are defined by each parser's INPUT_FILE_TYPES
        auxiliary_files = {}
        for file_type in self.INPUT_FILE_TYPES:
            for exact in file_type.exact:
                if hint.is_dir():
                    # Peak inside.
                    if Path(hint, exact).exists():
                        auxiliary_files[self.INPUT_FILE_TYPES[file_type]] = Path(hint, exact)
                
                elif Path(hint.parent, exact).exists():
                    auxiliary_files[self.INPUT_FILE_TYPES[file_type]] = Path(hint.parent, exact)
                
                elif hint.name == exact:
                    auxiliary_files[self.INPUT_FILE_TYPES[file_type]] = hint

            for extension in file_type.extensions:
                if hint.is_dir():
                    # Peak inside.
                    if Path(hint, basename).with_suffix(extension).exists():
                        auxiliary_files[self.INPUT_FILE_TYPES[file_type]] = Path(hint, basename).with_suffix(extension)

                if hint.with_suffix(extension).exists():
                    auxiliary_files[self.INPUT_FILE_TYPES[file_type]] = hint.with_suffix(extension)
        
        return auxiliary_files
    
    @classmethod
    def sort_log_files(self, log_files):
        """
        Sort a list of log files into a particular order, if required for this parser.
        """
        return log_files
    
    @property
    def log_file_path(self):
        """
        The main log file.
        """
        for log_file in self.log_file_paths:
            if log_file.suffix.lower() == ".log":
                return log_file
            
        return self.log_file_paths[0]
            
    @property
    def name(self):
        """
        Short name to describe this calculation result.
        """
        return self.mol_name or self.log_file_path.with_suffix("").name
    
    @property
    def description(self):
        """
        A name/path that describes the file(s) being parsed, used for error messages etc.
        """
        return self.log_file_path
        
    def post_parse(self):
        """
        Perform any required operations after line-by-line parsing.
        """
        super().post_parse()

        # Add our name.
        if self.name is not None:
            self.data.metadata['name'] = self.name
        
        # Set our file paths.
        self.data.metadata['log_files'] = self.log_file_paths
        self.data.metadata['auxiliary_files'] = self.auxiliary_files

