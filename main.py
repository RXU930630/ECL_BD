"""选择一个任务，运行 python main.py。物理条件在 parameters.py，精度在 numerical.py。"""

TASK = 'friction'
# contact       微观弹性接触，压力取 CONDITIONS.pressure_pa
# flow_factors  压力和剪切流动因子，压力同上
# macro_contact 圆柱弹性干接触
# leakage       液体或气体泄漏，使用 LEAKAGE 中的密封几何
# friction      干摩擦 / 混合润滑，按材料和几何自动选择
# strength_fit  从实验表拟合混合润滑的常数界面剪切强度

SAVE_PLOTS = True
OUTPUT_DIRECTORY = 'results/run'  # 选择空目录，保留已有结果


def main():
    from pathlib import Path
    import sys
    root = Path(__file__).resolve().parent
    sys.path.insert(0, str(root / 'src'))
    try:
        import parameters
        from persson_contact.tasks import prepare
        from persson_contact.workflow import run_project
        params, flags = prepare(parameters, TASK, root, OUTPUT_DIRECTORY)
        print(f'{TASK} → {params["output_directory"]}', flush=True)
        run_project(params, base_directory=root, save_plots=SAVE_PLOTS, **flags)
    except ModuleNotFoundError as exc:
        print(f'缺少 {exc.name}，请检查解压目录并运行 python -m pip install -r requirements.txt')
        return 2
    except (ValueError, NotImplementedError, OSError, KeyError) as exc:
        print(f'无法执行：{exc}')
        return 2
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
