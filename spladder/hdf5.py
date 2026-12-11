import sys
import uuid
import h5py
import numpy as np

def set_file_id(h5fid):
    """give the hdf5 file a unique ID, so files derived from it can tell whether it was replaced"""
    h5fid.attrs['spladder_id'] = uuid.uuid4().hex

def get_file_id(fname):
    """return the unique ID of the hdf5 file, None for files of earlier versions"""
    with h5py.File(fname, 'r') as IN:
        file_id = IN.attrs.get('spladder_id')
    if isinstance(file_id, bytes):
        file_id = file_id.decode()
    return file_id

def appendToHDF5(file, data, name, faxis=0, daxis=0):
    """
    Goal of this function is to append more data to and
    existing HDF5 data entry.
    The dimensions other than the appending dimension have to match.

    
    """

    ### get shape of file object we append to
    fshape = file[name].shape
    ### get shape of data we want to append
    dshape = data.shape

    ### force one dimensional input data into the right form
    if len(fshape) > 1 and len(dshape) == 1 and faxis == 0:
        data = data[np.newaxis, :]
        dshape = data.shape

    shapediff = len(fshape) - len(dshape)
    assert shapediff in [0, 1]

    ### data with one dimension less is a single slice along faxis
    if shapediff == 1:
        data = np.expand_dims(data, faxis)
        dshape = data.shape
        daxis = faxis

    ### check whether axes have been chosen correctly
    assert faxis < len(fshape)
    assert daxis < len(dshape)

    ### check that axes are compatible
    cfaxis = [x for i, x in enumerate(fshape) if i != faxis]
    cdaxis = [x for i, x in enumerate(dshape) if i != daxis]
    assert(cfaxis == cdaxis)

    ### compute new shape, resize and add
    newshape = [x if i != faxis else x + data.shape[daxis] for i, x in enumerate(fshape)]
    file[name].resize(newshape)
    append_string = 'file[name][' + ''.join([':,' if i != faxis else 'fshape[%i]:,' % i for i, x in enumerate(fshape)]).strip(',') + '] = data'
    exec(append_string)


