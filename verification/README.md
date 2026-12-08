# 复现验证
本次使用原研究 WAC、JP2、LBL 与六份裁剪 Clementine TIFF，运行统一入口 `run.py --all`，七步退出状态均成功。随后运行 `verify.py`，30份原研究数值文件在规定容差内全部通过。测试环境为 Linux Python 3.13.5；详见 environment.json 与 verification.json。完成测试后新增比较图拼接并单独运行验证；增加 Windows/macOS 中文字体回退逻辑不改变数值运算。未测试全球原始 Clementine TIFF 自动裁剪路径，也未在 Windows 上执行完整流程。
