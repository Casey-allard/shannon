"""Check a generated role extension with the pinned Lean compiler and frozen project."""
import argparse
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time


def object_path(module):
    return Path(*module.split('.')).with_suffix('.olean')


def save_json(path, data):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


@lru_cache(maxsize=2048)
def hash_file_at_stat(path, identity):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    if file_identity(path) != identity:
        raise ValueError(f'File changed while hashing {path}')
    return digest.hexdigest()


def file_identity(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def file_digest(path):
    return hash_file_at_stat(path, file_identity(path))


def object_digest(obj):
    # Lean may split a module between the main object, private elaboration
    # data, server data, and executable IR used by tactics.
    siblings = [obj, Path(str(obj) + '.private'), Path(str(obj) + '.server'), obj.with_suffix('.ir')]
    return {path.name: file_digest(path) for path in siblings if path.exists()}


def release_audit(extension, metadata, binary, env, external_fingerprints, version):
    base = metadata['module']
    claims = {
        base + '.GeneratedDAG.Final': metadata['namespace'] + '.GeneratedDAG.c7LowerBound',
        base + '.ReleaseGate': metadata['namespace'] + '.certifiedLowerBound',
    }
    logs = extension / 'logs'
    approved = {'propext', 'Classical.choice', 'Quot.sound'}
    for module, claim in claims.items():
        source = extension / 'lean' / object_path(module).with_suffix('.lean')
        commands = ([binary / 'lean', '-j', '1', '--root', extension / 'lean', source],
                    [binary / 'leanchecker', '-v', module])
        for label, command in zip(('axioms', 'leanchecker'), commands, strict=True):
            result = subprocess.run(command, cwd=extension, env=env, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            (logs / (module + '.' + label + '.log')).write_text(result.stdout)
            if result.returncode:
                raise RuntimeError(result.stdout)
            if label == 'axioms':
                pattern = re.escape(f"'{claim}' depends on axioms: [") + r'([^\]]*)\]'
                inventories = re.findall(pattern, result.stdout)
                if not inventories or any({a.strip() for a in x.split(',')} != approved for x in inventories):
                    raise ValueError(f'Unexpected transitive axioms for {claim}: {result.stdout}')
    source_root = extension / 'lean'
    source_hashes = {p.relative_to(source_root).as_posix(): file_digest(p)
                     for p in source_root.rglob('*.lean')}
    source_manifest = json.dumps(source_hashes, sort_keys=True, separators=(',', ':')).encode()
    release = {
        'generated_source_files': len(source_hashes),
        'source_manifest_sha256': hashlib.sha256(source_manifest).hexdigest(),
        'lean': version, 'root': metadata['root'], 'M': metadata['M'],
        'transitive_axioms': {claim: sorted(approved) for claim in claims.values()},
        'standalone_kernel_replays': list(claims),
        'external_imports_sha256': external_fingerprints,
    }
    save_json(extension / 'kernel-release.json', release)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('formalization', 'extension', 'lean_bin'):
        parser.add_argument(arg, type=Path)
    parser.add_argument('--reuse-objects', action='append', default=[], type=Path,
                        help='checked object directory of a separately named extension')
    parser.add_argument('--wait', action='store_true', help='poll for dependencies of the frozen project')
    parser.add_argument('--target', help='compile a particular module in place of the full extension')
    parser.add_argument('--audit-only', action='store_true',
                        help='freshly replay the two release modules of an already completed build')
    args = parser.parse_args()
    extension = args.extension.resolve()
    physical = args.formalization.resolve()
    binary = args.lean_bin.resolve()
    metadata = json.loads((extension / 'preparation.json').read_text())
    target = args.target or metadata['module'] + '.ReleaseGate'
    release_target = target == metadata['module'] + '.ReleaseGate'
    if args.audit_only and not release_target:
        parser.error('--audit-only requires the release target')

    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ['PATH'])
    version = subprocess.check_output([binary / 'lean', '--version'], env=env, text=True).strip()
    if 'version 4.32.2,' not in version:
        raise ValueError(f'Unexpected toolchain {version}')
    lake_path = subprocess.check_output([binary / 'lake', 'env', 'printenv', 'LEAN_PATH'],
                                        cwd=physical, env=env, text=True).strip()
    roots = [path.resolve() for path in args.reuse_objects]
    roots.extend((physical / name).resolve() for name in lake_path.split(os.pathsep) if name)
    objects = extension / 'objects'
    objects.mkdir(exist_ok=True)
    env.update(LEAN_PATH=os.pathsep.join(map(str, [objects, *roots])), LEAN_NUM_THREADS='1')
    source_root = extension / 'lean'
    sources = {'.'.join(p.relative_to(source_root).with_suffix('').parts): p
               for p in source_root.rglob('*.lean')}
    graph = {name: re.findall(r'^import ([\w.]+)$', path.read_text(), re.M)
             for name, path in sources.items()}
    logs = extension / 'logs'
    logs.mkdir(exist_ok=True)
    progress = extension / 'compile-progress.json'

    requested = [target]
    reachable = set()
    if target not in graph:
        raise ValueError(f'Missing generated target {target}')
    while requested:
        module = requested.pop()
        if module in graph and module not in reachable:
            reachable.add(module)
            requested.extend(graph[module])
    external = {dependency for module in reachable for dependency in graph[module] if dependency not in graph}

    def locate_external(module):
        for root in roots:
            path = root / object_path(module)
            if path.is_file():
                return path
        return None

    fingerprints = {}
    if not args.audit_only:
        pending = set(reachable)
        stamps = {}
        while pending:
            available = {dep: path for dep in external if (path := locate_external(dep))}
            ready = [m for m in pending if all(d in stamps or d in available for d in graph[m])]
            if not ready:
                missing = sorted(external.difference(available))
                if not missing:
                    raise ValueError('Cycle in local imports')
                save_json(progress, {'status': 'waiting for frozen imports', 'remaining': len(pending),
                                     'missing_imports': missing})
                if not args.wait:
                    raise SystemExit(2)
                time.sleep(30)
                continue

            module = min(ready, key=lambda name: ('Book' not in name, name))
            inputs = {}
            for dependency in graph[module]:
                if dependency in stamps:
                    inputs[dependency] = stamps[dependency]
                else:
                    origin = available[dependency]
                    current = object_digest(origin)
                    if dependency in fingerprints and current != fingerprints[dependency]:
                        raise ValueError(f'External import changed during compilation: {dependency}')
                    fingerprints[dependency] = current
                    inputs[dependency] = current
            signature = {'lean': version, 'module': module, 'source_sha256': file_digest(sources[module]),
                         'imports': inputs}
            digest = hashlib.sha256(json.dumps(signature, sort_keys=True).encode()).hexdigest()
            obj = objects / object_path(module)
            stamp_file = logs / (module + '.inputs.json')
            previous = json.loads(stamp_file.read_text()) if stamp_file.exists() else {}
            if (previous.get('input_sha256') != digest or not obj.exists()
                    or previous.get('object_sha256') != object_digest(obj)):
                obj.parent.mkdir(parents=True, exist_ok=True)
                print(f'{len(pending)} remaining: {module}', flush=True)
                command = [binary / 'lean', '-j', '1', '--root', source_root, '-o', obj, sources[module]]
                log = logs / (module + '.log')
                with log.open('w') as stream:
                    result = subprocess.run(command, cwd=extension, env=env, stdout=stream,
                                            stderr=subprocess.STDOUT)
                if result.returncode:
                    raise RuntimeError(log.read_text()[-4500:])
                previous = {'input_sha256': digest, 'object_sha256': object_digest(obj)}
                save_json(stamp_file, previous)
            stamps[module] = previous
            pending.remove(module)
            save_json(progress, {'status': 'building', 'last': module, 'remaining': len(pending)})

    if release_target:
        for module in external:
            origin = locate_external(module)
            if origin is None:
                raise ValueError(f'Missing release import {module}')
            current = object_digest(origin)
            if module in fingerprints and current != fingerprints[module]:
                raise ValueError(f'External import changed before release: {module}')
            fingerprints[module] = current
        release_audit(extension, metadata, binary, env, dict(sorted(fingerprints.items())), version)
    if not args.audit_only:
        save_json(progress, {'status': 'kernel checked', 'target': target})
    print('PASSED', target, flush=True)


if __name__ == '__main__':
    main()
