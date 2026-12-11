"""Which setting silences warp 1.19 init/module-load messages: none, wp.config.quiet = True, or wp.config.log_level = wp.LOG_WARNING."""
import sys, warp as wp
mode = sys.argv[1]
if mode == "quiet": wp.config.quiet = True
if mode == "log": wp.config.log_level = wp.LOG_WARNING
wp.init()
@wp.kernel
def k(a: wp.array(dtype=float)):
    a[wp.tid()] = 1.0
x = wp.zeros(4); wp.launch(k, dim=4, inputs=[x]); wp.synchronize()
