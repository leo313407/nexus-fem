#!/usr/bin/env python3
"""Construct actual changed input; fail if the intended parameter is absent."""
import json,pathlib,sys,yaml
source,target,mode=map(str,sys.argv[1:]);data=yaml.safe_load(pathlib.Path(source).read_text())
property=data['materials'][0]['properties']['thermal_conductivity']
if mode=='parameter':
 value=property['parameters']['reference_value'];assert isinstance(value,dict)
 value['value']+=.1
elif mode=='provider_data':property['provider']='material_library.staged_linear_temperature'
elif mode=='staging':property['execution']='host_staged'
elif mode=='time_level':data['systems'][0]['material_state']['temperature']['time_level']='predictor'
else:raise ValueError(mode)
pathlib.Path(target).write_text(json.dumps(data,indent=2))
