"""Tiny synthetic CSR, exact arithmetic and independent support-set tests."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np
from scipy import sparse

import support_math as math


def make_csr(handle, dense):
    csr = sparse.csr_matrix(dense)
    x = handle.create_group('X')
    x.attrs['encoding-type'] = 'csr_matrix'
    x.attrs['shape'] = dense.shape
    for key, data in [('data',csr.data),('indices',csr.indices),('indptr',csr.indptr)]:
        x.create_dataset(key, data=data)
    return x


class SupportMathTests(unittest.TestCase):
    def test_extracted_source_dense_and_streamed_moments_bit_exact_over256rows(self):
        rng = np.random.default_rng(801239)
        dense = rng.integers(0, 24, (513, 7), dtype=np.int64)
        dense[:,0] += 1
        dense[:,-1] = 0
        function = math.load_control_moments()
        expected = function(dense)
        with tempfile.TemporaryDirectory() as temporary:
            with h5py.File(Path(temporary)/'toy.h5ad', 'w') as handle:
                backed = math.BackedControls(make_csr(handle,dense))
                actual = function(backed)
                self.assertEqual(backed.max_dense_rows,256)
                self.assertEqual(backed.max_dense_bytes,256*7*8)
                self.assertEqual(backed.slice_calls,9)
        for actual_row, expected_row in zip(actual,expected):
            self.assertEqual(actual_row.dtype,np.float64)
            self.assertTrue(np.array_equal(actual_row.view(np.uint64),expected_row.view(np.uint64)))
        self.assertEqual(actual[0][-1],0)

    def test_control_slice_refuses_full_materialization(self):
        dense = np.ones((300,4),dtype=np.int64)
        with tempfile.TemporaryDirectory() as temporary:
            with h5py.File(Path(temporary)/'toy.h5ad', 'w') as handle:
                backed = math.BackedControls(make_csr(handle,dense))
                with self.assertRaisesRegex(RuntimeError,'SLICE_EXCEEDS256'):
                    backed[:]

    def test_float32_duplicate_densification_precedes_int64_cast_like_actual_caller(self):
        # Float32 duplicate accumulation loses one UMI at2**24, unlike first
        # converting individual stored values toint64. Match actual caller.
        ptr=np.array([0,2,3],dtype=np.int32)
        indices=np.array([0,0,1],dtype=np.int32)
        values=np.array([2**24,1,3],dtype=np.float32)
        expected=np.asarray(sparse.csr_matrix((values,indices,ptr),shape=(2,2)).todense(),dtype=np.int64)
        with tempfile.TemporaryDirectory() as temporary:
            with h5py.File(Path(temporary)/'toy.h5ad','w') as handle:
                x=handle.create_group('X');x.attrs['encoding-type']='csr_matrix';x.attrs['shape']=(2,2)
                for key,value in [('data',values),('indices',indices),('indptr',ptr)]:x.create_dataset(key,data=value)
                actual=math.BackedControls(x)[:2]
        self.assertTrue(np.array_equal(actual,expected))
        self.assertEqual(actual[0,0],2**24)

    def test_control_zero_library_and_noninteger_counts_fail(self):
        for dense, message in [(np.array([[0,0],[1,0]],dtype=np.int64),'ZERO_LIBRARY'),
                               (np.array([[1.5,0],[1,0]]),'NONNEGATIVE_INTEGER'),
                               (np.array([[np.nan,1],[1,0]]),'NONNEGATIVE_INTEGER'),
                               (np.array([[-1,1],[1,0]]),'NONNEGATIVE_INTEGER')]:
            with self.subTest(message=message),tempfile.TemporaryDirectory() as temporary:
                with h5py.File(Path(temporary)/'toy.h5ad','w') as handle:
                    backed=math.BackedControls(make_csr(handle,dense))
                    with self.assertRaisesRegex(RuntimeError,message):
                        backed.sum(axis=1)

    def toy(self):
        before=np.zeros((3,4),dtype=np.float64)
        after=before.copy();after[0,0]=-.12;after[1,1]=-.22;after[2,0]=-.12;after[2,2]=-.12
        targets=['zero_only','positive_tiny','mixed'];genes=['G0','G1','G2','G3']
        p=np.array([0,np.nextafter(0.,1.),.5,.5],dtype=np.float64)
        approved=[dict(context='B',target=targets[i],row_idx=i,gene_idx=j,gene=genes[j],before=0.,after=float(after[i,j]))
                  for i,j in zip(*np.nonzero(before!=after))]
        return before,after,targets,genes,p,approved

    def test_exact_zero_and_smallest_positive_support_classified_without_tolerance(self):
        result=math.classify_differences('B',*self.toy())
        self.assertEqual(['mixed','positive_tiny'],result['expected_effective_changed_targets'])
        self.assertEqual(['zero_only'],result['zero_support_only_targets'])
        self.assertEqual(4,len(result['changed_coordinates']))
        json.dumps(result,allow_nan=False)

    def test_unapproved_coordinate_and_missing_approved_coordinate_fail(self):
        args=list(self.toy());args[-1]=args[-1][:-1]
        with self.assertRaisesRegex(RuntimeError,'OUTSIDE_APPROVED'):
            math.classify_differences('B',*args)
        args=list(self.toy());args[1]=args[1].copy();args[1][2,2]=0
        with self.assertRaisesRegex(RuntimeError,'NOT_REPRODUCED'):
            math.classify_differences('B',*args)

    def test_approved_float_bits_and_axis_mismatch_fail(self):
        args=list(self.toy());args[-1][0]['after']=-.1200000000001
        with self.assertRaisesRegex(RuntimeError,'FLOAT_BITS_MISMATCH'):
            math.classify_differences('B',*args)
        args=list(self.toy());args[-1][0]['gene']='WRONG'
        with self.assertRaisesRegex(RuntimeError,'AXIS_MISMATCH'):
            math.classify_differences('B',*args)

    def test_signed_zero_change_rejected_as_bit_numeric_mismatch(self):
        args=list(self.toy());args[1]=args[1].copy();args[1][0,3]=-0.
        with self.assertRaisesRegex(RuntimeError,'BITWISE_D_DIFF_MISMATCH'):
            math.classify_differences('B',*args)

    def test_nan_inf_d_and_negative_or_nan_support_fail(self):
        for value in (np.nan,np.inf):
            args=list(self.toy());args[1]=args[1].copy();args[1][0,3]=value
            with self.assertRaisesRegex(RuntimeError,'D_NAN_INF'):
                math.classify_differences('B',*args)
        for value in (-.1,np.nan):
            args=list(self.toy());args[4]=args[4].copy();args[4][0]=value
            with self.assertRaisesRegex(RuntimeError,'EXACT_CONTROL_P_INVALID'):
                math.classify_differences('B',*args)

    def test_nullable_decoder_only_values_and_missing_mask_rejected(self):
        class Decoder:
            @staticmethod
            def _vector(dataset,n):
                assert isinstance(dataset,h5py.Dataset) and dataset.name.endswith('/values')
                return [x.decode() for x in dataset[:]]
        with tempfile.TemporaryDirectory() as temporary:
            with h5py.File(Path(temporary)/'toy.h5ad','w') as handle:
                var=handle.create_group('var');var.attrs['_index']='index'
                index=var.create_group('index');index.attrs['encoding-type']='nullable-string-array'
                mask=index.create_dataset('mask',data=np.array([False,False]))
                index.create_dataset('values',data=np.array(['G0','G1'],dtype=h5py.string_dtype()))
                math.control_gene_names(handle,['G0','G1'],Decoder)
                mask[0]=True
                with self.assertRaisesRegex(RuntimeError,'MISSING_CONTROL_GENE_NAMES'):
                    math.control_gene_names(handle,['G0','G1'],Decoder)

    def test_historical_writable_sidecar_accepted_only_by_exact_single_read_sha(self):
        with tempfile.TemporaryDirectory() as temporary:
            path=Path(temporary)/'sidecar.json';path.write_text('{"coordinates": []}');path.chmod(0o644)
            digest=hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(RuntimeError,'IMMUTABLE_METADATA'):
                math.frozen_json(path,digest)
            self.assertEqual({'coordinates':[]},math.frozen_json(path,digest,require_immutable=False))
            path.write_text('{"coordinates": [1]}')
            with self.assertRaisesRegex(RuntimeError,'METADATA_SHA_MISMATCH'):
                math.frozen_json(path,digest,require_immutable=False)


if __name__=='__main__':
    unittest.main()
