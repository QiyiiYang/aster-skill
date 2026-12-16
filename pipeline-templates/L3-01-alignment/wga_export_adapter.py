"""Build an isolated noDupes adapter from an explicitly pinned installed Cactus source."""
from __future__ import annotations

import ast
from pathlib import Path

from workflow_io import PipelineError, sha256


def prepare(source, expected_hash, target):
    source=Path(source)
    if sha256(source)!=expected_hash: raise PipelineError('Installed cactus_hal2maf source hash differs from the confirmed pin')
    text=source.read_text();tree=ast.parse(text)
    if '--noDupes' in text:
        raise PipelineError('Source already contains noDupes; select and verify the native interface')
    cli=[];commands=[]
    for node in ast.walk(tree):
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='add_argument' and node.args and isinstance(node.args[0],ast.Constant) and node.args[0].value=='--onlyOrthologs':
            cli.append(node)
        if isinstance(node,ast.If) and isinstance(node.test,ast.Attribute) and isinstance(node.test.value,ast.Name) and node.test.value.id=='options' and node.test.attr=='onlyOrthologs':
            commands.append(node)
    functions=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='hal2maf_cmd']
    if len(cli)!=1 or len(commands)!=1 or len(functions)!=1 or not functions[0].lineno<=commands[0].lineno<=functions[0].end_lineno:
        raise PipelineError('Unsupported Cactus export implementation; no source adaptation applied')
    lines=text.splitlines(keepends=True)
    insertions={cli[0].lineno-1:' '*cli[0].col_offset+"parser.add_argument('--noDupes', action='store_true', help='Ignore paralogy edges in every HAL export chunk')\n",
                commands[0].lineno-1:' '*commands[0].col_offset+"if options.noDupes:\n"+' '*(commands[0].col_offset+4)+"cmd += ' --noDupes'\n"}
    for at,value in sorted(insertions.items(),reverse=True): lines.insert(at,value)
    patched=''.join(lines)
    if not any(isinstance(n,ast.If) and isinstance(n.test,ast.Compare) and isinstance(n.test.left,ast.Name) and n.test.left.id=='__name__' for n in tree.body):
        patched+='\nif __name__ == "__main__":\n    main()\n'
    ast.parse(patched)
    Path(target).write_text(patched)
    return dict(original_source=str(source),original_sha256=expected_hash,isolated_sha256=sha256(target),
                shared_installation_modified=False)
