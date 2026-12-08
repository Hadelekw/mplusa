from inspect import getmembers, getmodule, isfunction


def get_module_functions(module):
    result = []
    for func_name, func in getmembers(module, isfunction):
        if getmodule(func_name) == module:
            result.append(func)
    return result
