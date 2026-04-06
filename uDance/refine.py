from uDance.PoolAstralWorker import PoolAstralWorker


def refine(options):

    partition_worker = PoolAstralWorker()
    partition_worker.set_class_attributes(options)
    partition_worker.worker(options.partition_dir)

    # insert back removed duplicates
    # besttree = join(options.output_fp,"jobsizes.txt")
