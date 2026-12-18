#!/usr/bin/env python3
"""Create a deterministic runtime ZIP using an explicit allowlist.

No historical results, validation fixtures, Git metadata, environment, caches,
user experiments, source attachments, binaries, or installed dependencies.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tomllib
import zipfile


def package_files(root):
    root=Path(root)
    names=['main.py','numerical.py','scripts/materials.py','scripts/verify_inputs.py',
        'inputs/materials/DemoSLS/material.json','inputs/materials/DemoSLS/master_curve.dat',
        'inputs/materials/DemoSLS/shift_factors.dat','inputs/materials/README.md','parameters.py','pyproject.toml','requirements.txt',
        'docs/contact_area.md','docs/local_run.md','docs/viscoelastic.md','docs/shear_strength_fit.md','docs/finite_geometry.md','docs/mixed_numerical_checks.md','docs/output_format.md',
        'inputs/experiment_template.xlsx','inputs/experiment_template.csv','scripts/create_experiment_workbook.py',
        'examples/data/roughness_psd.dat','examples/data/seal_pressure_profile.csv',
        'examples/local_interface.py','examples/contact_shear_model.py','examples/dry_contact.json',
        'examples/fit_demo.py','scripts/check_installation.py','scripts/build_local_package.py',
        'scripts/update_runtime.py','scripts/recover_fit.py']
    names+=['inputs/mixed_benchmark_psd.dat','examples/mixed_comparison/README.md',
            'examples/silicone_forward_parameters.py']
    names+=sorted(str(p.relative_to(root)).replace('\\','/') for p in
                  (root/'examples/mixed_comparison/fortran_inputs').iterdir() if p.is_file())
    names+=sorted(str(p.relative_to(root)).replace('\\','/') for p in (root/'src/persson_contact').rglob('*.py') if '__pycache__' not in p.parts)
    names+=sorted(p.relative_to(root).as_posix() for p in (root/'examples/viscoelastic').glob('*') if p.is_file())
    names+=['examples/mixed_sensitivity/check.py','examples/mixed_sensitivity/README.md','examples/mixed_sensitivity/verify.py']
    files={name:(root/name).read_bytes() for name in names}
    readme=root/'README_LOCAL.md'
    files['README.md']=(readme if readme.exists() else root/'README.md').read_bytes()
    return files


def trial_preset(files,preset):
    if preset is None or preset=='mixed_benchmark':
        return files
    if preset!='silicone_cylinder':
        raise ValueError('Unknown local trial preset')
    files = dict(files)
    files['parameters.py'] += b"""
# Silicone trial, supply experiment.xlsx before fitting
MATERIAL['elastic']['young_modulus_pa'] = 1.8e6
GEOMETRY['type'] = 'finite_cylindrical_pad'
ROUGHNESS['upper'].update(path='examples/data/roughness_psd.dat', tail_is_extrapolated=True)
CONDITIONS.update(load_type='normal_force', normal_force_n=100.)
FLUID['viscosity_pa_s'] = 1.
"""
    files['main.py'] = files['main.py'].replace(b"TASK = 'friction'", b"TASK = 'strength_fit'")
    return files


def build_package(root,output,*,preset=None):
    root=Path(root).resolve();output=Path(output).resolve()
    if output.exists():raise FileExistsError(f'不覆盖已有包：{output}')
    version=tomllib.loads((root/'pyproject.toml').read_text(encoding='utf-8'))['project']['version']
    runtime=re.search(r'__version__\s*=\s*"([^"]+)"',(root/'src/persson_contact/__init__.py').read_text(encoding='utf-8'))
    if runtime is None or runtime[1]!=version:raise ValueError('Runtime/project versions differ')
    files=trial_preset(package_files(root),preset)
    try:commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,stderr=subprocess.DEVNULL).decode().strip()
    except (OSError,subprocess.CalledProcessError):commit=None
    metadata={'project':'ECL_BD','version':version,'channel':'viscoelastic-development',
        'source_base_commit':commit,'configuration_preset':preset,
        'status':'Three-file interface. Viscoelastic dry friction and local contact and transport tables only.',
        'scope':'Runtime source and input templates only; no historical calculation results or experimental data.',
        'files':{name:{'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)} for name,data in sorted(files.items())}}
    files['PACKAGE_MANIFEST.json']=(json.dumps(metadata,indent=2,ensure_ascii=False)+'\n').encode()
    prefix='ECL_BD/'
    output.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(output,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as archive:
        for name,data in sorted(files.items()):
            info=zipfile.ZipInfo(prefix+name,date_time=(2026,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED
            info.external_attr=0o100644<<16;info.create_system=3
            archive.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(output) as archive:
        if archive.testzip() is not None:raise ValueError('ZIP integrity check failed')
        for name,entry in metadata['files'].items():
            if hashlib.sha256(archive.read(prefix+name)).hexdigest()!=entry['sha256']:raise ValueError('Package hash mismatch')
    checksum=hashlib.sha256(output.read_bytes()).hexdigest()
    output.with_suffix(output.suffix+'.sha256').write_text(checksum+'  '+output.name+'\n', encoding='utf-8')
    return {'path':str(output),'sha256':checksum,'version':version,'files':len(files),'bytes':output.stat().st_size}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--preset',choices=['silicone_cylinder','mixed_benchmark'],default=None)
    args=parser.parse_args();print(json.dumps(build_package(args.root,args.output,preset=args.preset),indent=2))


if __name__=='__main__':main()
