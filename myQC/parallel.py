
from multiprocessing import Pool
from functools import partial

# Define a top-level function to handle unpacking of arguments
def run_with_unpacking(args):
    func, func_args = args
    return func(*func_args)

def parallel_runner(func, parallel=1, shared_args = {}, args = None, starmap=False):
    '''
    if `parallel == 1`, it runs the tasks one by one
    ```
        return [func(*arg, **shared_args) for arg in args]
    ```

    Otherwise, it run `parallel` threads to finish the computation.

    Args:

        starmap(bool): control if creating tasks from `args` in natural order or randomly

    '''
    if parallel == 1 :
        print(f'calculating {args}')
        return [func(*arg, **shared_args) for arg in args]

    run_with_args = partial(func, **shared_args)
    # if parallel > 1:
    with Pool(parallel) as p:
        if starmap:
            # Use itertools.starmap to unpack arguments for imap_unordered
            map_func = lambda f, iterable: p.imap_unordered(run_with_unpacking, ((f, arg) for arg in iterable))
        else:
            map_func = p.imap_unordered  # Use imap_unordered for better load balancing
        
        results = list(map_func(run_with_args, args))  # Convert the iterator to a list to get all results
    
    return results