"""Read an authenticated project tail certificate for the original grouped normalization."""
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

OLD=Fraction('0.00019100525835')

def read_variance(path):
    if path is None:return OLD,None
    file=Path(path)
    data=json.loads(file.read_text(encoding='utf-8-sig'))
    if (data['D'],data['height'],data['status'])!=(-83,10000,'certified'):
        raise ValueError('wrong discriminant, cutoff, or certificate status')
    v=Fraction(data['variance_upper'])
    assert 0<v<=OLD
    return v,sha256(file.read_bytes()).hexdigest()
