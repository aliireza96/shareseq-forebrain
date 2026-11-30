# Earlier library delivery

The archived demultiplexer accepts paired FASTQs with the construct appended to the read identifier, a library YAML, output directory and P5 orientation. See `python demux_read_id.py --help`. This preserves the earlier barcode-matching implementation for comparison with the production workflow. Its historical alignment and count outputs are external study inputs. In particular, the litter B RNA analysis uses unstranded GENCODE M10 counts at MAPQ 10. Use the main preprocessing workflow to inspect a new delivery before choosing offsets and orientation.
