"""Small test utilities for the current input contract, without legacy translation."""
from pathlib import Path
import yaml

def load_case(path):
    path = Path(path).resolve()
    case = yaml.safe_load(path.read_text())
    def resolve(value):
        if isinstance(value, dict):
            for key, item in value.items():
                if (key == 'file' or key.endswith('_file')) and isinstance(item, str) and item:
                    value[key] = str((path.parent / item).resolve())
                else:
                    resolve(item)
        elif isinstance(value, list):
            for item in value:
                resolve(item)
    resolve(case)
    return case

def term(system, name):
    matches = [item for item in system['equation']['kernels'] if item['name'] == name]
    if len(matches) != 1:
        raise ValueError(f'Expected one contribution named {name}')
    return matches[0]
