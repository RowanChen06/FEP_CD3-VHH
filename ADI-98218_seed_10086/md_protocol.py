"""当前 Framework 的 MD 入口。阶段目录和清单由本地 fep_common 确定。
第 5、7、8 步共用根目录 md_workflow 的模板渲染、重启核验与本机 GPU 调度。
"""

from fep_common import main

from md_workflow.engine import prepare, run_stage
from md_workflow.logs import last_step as last_step
from md_workflow.logs import minimum_records as minimum_records


def launch(stage, description):
    from md_workflow.reports import simulation_summary

    return main(
        stage,
        lambda case, args: run_stage(stage, case, args),
        description,
        prepare_batch=lambda args: prepare(stage, args),
        report_batch=lambda selected, outcomes, args: simulation_summary(
            stage, selected, outcomes, args
        ),
    )
