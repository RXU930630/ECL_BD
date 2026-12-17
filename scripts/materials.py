"""List the local DMA library or import a single Persson material (no source files modified)."""
import argparse
import json
from pathlib import Path
import shutil
import sys
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from persson_contact.viscoelastic_material import MasterCurve, read_three_columns

FILES = {
    'master_curve.dat': 'IN_TREADCOMPOUND.1frequency.Hz.2ReE.MPa.3ImE.MPa',
    'shift_factors.dat': 'IN_TREADCOMPOUND.1temperature.C.2aT.3bT',
    'nonlinear.dat': 'IN_TREADCOMPOUND.Nonlinear.1strain.2ratioReE.3ratioImE',
}


def check(directory):
    meta = json.loads((directory/'material.json').read_text(encoding='utf-8-sig'))
    ref = meta['reference_temperature_c']
    shift = directory/'shift_factors.dat'
    curve = directory/'master_curve.dat'
    MasterCurve(curve, .5, reference_temperature_c=ref, temperature_c=ref,
                modulus_type=meta['modulus_type'], shift_factors_file=shift if shift.exists() else None)
    _, data = read_three_columns(curve)
    print(f"{directory.name}  {meta['modulus_type']}  Tref={ref} °C  "
          f"{len(data)} points  {data[0,0]:g}–{data[-1,0]:g} Hz  shift={shift.exists()}")


def copy_data(source, target):
    if source.is_dir():
        for dest, old in FILES.items():
            candidates = [source/k for k in (old,dest) if (source/k).is_file()]
            if len(candidates)>1:
                raise ValueError(f'重复来源 {dest}')
            if candidates:
                shutil.copyfile(candidates[0],target/dest)
    else:
        with ZipFile(source) as archive:
            for dest, old in FILES.items():
                items = [n for n in archive.namelist() if Path(n).name in (old,dest)]
                if len(items)>1:
                    raise ValueError('压缩包中有多套材料，请指定解压后的单个目录')
                if items:
                    (target/dest).write_bytes(archive.read(items[0]))
    if not (target/'master_curve.dat').is_file():
        raise ValueError('未找到 master_curve.dat 或 Persson 模量文件')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library', type=Path, default=ROOT/'inputs/materials')
    parser.add_argument('--source', type=Path, help='单个材料目录或 ZIP')
    parser.add_argument('--name')
    parser.add_argument('--reference', type=float, help='实际参考温度 °C')
    parser.add_argument('--type', choices=('young','shear','reduced'))
    args = parser.parse_args()
    library = args.library
    if not args.source:
        for path in sorted(library.glob('*/material.json')):
            check(path.parent)
        return
    if (args.reference is None or not args.type or not args.name or args.name in ('.','..')
            or Path(args.name).name != args.name):
        parser.error('请指定 --name 材料名 --reference 参考温度 --type 模量类型')
    library.mkdir(parents=True,exist_ok=True)
    dest = library/args.name
    if dest.exists():
        parser.error(f'不覆盖已有目录 {dest}')
    with tempfile.TemporaryDirectory(dir=library) as tmp:
        folder = Path(tmp)/args.name
        folder.mkdir()
        copy_data(args.source, folder)
        meta = dict(name=args.name, reference_temperature_c=args.reference,
                    modulus_type=args.type, source=args.source.name)
        (folder/'material.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
        check(folder)
        folder.rename(dest)


if __name__ == '__main__':
    main()
